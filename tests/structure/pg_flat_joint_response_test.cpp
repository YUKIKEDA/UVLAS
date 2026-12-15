#include "../numerics/sparse_test_support.hpp"
#include "pg_flat_elastic_action.hpp"
#include "pg_flat_joint_response.hpp"
#include "pg_joint_fold.hpp"
#include "pg_joint_panel.hpp"
#include "pg_sparse_scaled_elimination.hpp"
#include "pg_surface_row_translation.hpp"

namespace {
using namespace pg_trace_test;
using namespace uvlas::structure::detail;
using pg_joint_panel::exact;
using pg_joint_panel::panel_at;
// At n=2 each of the sixteen stacked cells stores coefficients of
// u^a v^b in ten-by-ten order. For a=2 no translation in u is eligible.
// Verify the two v coefficients directly in every original column.
void check_second_shift(const PgGlobalConstraints& system, const PgConstraintSource& face,
                        std::size_t columns, const PgReferenceLimits& limits,
                        core::ResourcePlan& plan) {
    REQUIRE(face.rows == 1600);
    ReferenceArithmetic math{limits, plan};
    math.admit();
    const auto translation = PgSurfaceTranslation::prepare(math, system, face);
    for (core::Index degree = 0; degree < 2; ++degree) {
        CAPTURE(degree);
        const auto first = face.first_row + 20 + degree;
        const auto second = first + 100;
        const auto current = take(system.row(second));
        REQUIRE_FALSE(current.empty());
        REQUIRE(system.original_rows()[static_cast<std::size_t>(second)].power == 64 + degree);
        CHECK_FALSE(translation.dependent(math, system, first, take(system.row(first))));
        CHECK(translation.dependent(math, system, second, current));
        std::vector<Q> sum(columns);
        const auto add = [&](core::Index row, int weight) {
            for (const auto& term : take(system.row(row)))
                sum.at(static_cast<std::size_t>(term.column)) += weight * q(term.coefficient);
        };
        add(first, 1);
        if (degree == 0)
            add(first + 1, 2);
        add(first + 2 - degree, 4);
        add(second, -1);
        CHECK(std::ranges::all_of(sum, [](const Q& value) { return value == 0; }));
        // The first cell in a new strip has no v predecessor. Its rows
        // must never cross back into the preceding strip.
        const auto start = first + 400;
        if (degree == 0) {
            CHECK_FALSE(translation.dependent(math, system, start, take(system.row(start))));
        } else {
            // For u^2 v there is a separate identity across the u edge.
            std::ranges::fill(sum, Q{});
            for (core::Index j = 0; j < 10; ++j)
                add(face.first_row + 10 * j + 1, 1);
            add(face.first_row + 401, -1);
            add(face.first_row + 411, 1);
            add(start, -1);
            CHECK(std::ranges::all_of(sum, [](const Q& value) { return value == 0; }));
            CHECK(translation.dependent(math, system, start, take(system.row(start))));
        }
    }
    // The layout is (4*u_cell + v_cell)*100 + 10*u_power + v_power.
    // Compare coefficients of the two boundary polynomials at +1 and -1.
    std::vector<Q> residual(columns);
    const auto add = [&](core::Index offset, int weight) {
        for (const auto& term : take(system.row(face.first_row + offset)))
            residual.at(static_cast<std::size_t>(term.column)) += weight * q(term.coefficient);
    };
    const auto check = [&](core::Index offset) {
        CAPTURE(offset);
        const auto target = face.first_row + offset;
        const auto current = take(system.row(target));
        REQUIRE(current.size() > 1);
        CHECK(translation.dependent(math, system, target, current));
        CHECK_FALSE(translation.dependent(math, system, target, current.subspan(1)));
        CHECK(std::ranges::all_of(residual, [](const auto& value) { return value == 0; }));
        std::ranges::fill(residual, Q{});
    };
    for (core::Index i = 0; i < 10; ++i) {
        add(i, 1);
        add(100 + i, i % 2 == 0 ? -1 : 1);
    }
    check(109);
    for (core::Index i = 0; i < 10; ++i) {
        add(10 * i, 1);
        add(400 + 10 * i, i % 2 == 0 ? -1 : 1);
    }
    check(490);
    // The constant in the diagonally adjacent cell has both shifts,
    // with the common contribution from the first cell subtracted once.
    add(500, 1);
    for (core::Index i = 0; i <= 2; ++i) {
        add(100 + 10 * i, -(1 << i));
        add(400 + i, -(1 << i));
        for (core::Index j = 0; j <= 2; ++j)
            add(10 * i + j, 1 << (i + j));
    }
    check(500);
}

// Number layers by increasing global z in the base and increasing global x in the rib.
// Use only this numbering, never the source's endpoint bindings, to predict jumps.
void verify_assembly(const PgGlobalConstraints& system, const std::vector<PgPreparedPatch>& panels,
                     std::size_t layers, core::Index mesh, Fixture& f,
                     const PgReferenceLimits& limits, core::Workspace& workspace,
                     core::ResourcePlan& plan) {
    const auto n = panels.front().reference_coordinates().size();
    const auto shift = [](std::size_t p) -> Q { return (p + 1) * (p + 1); };
    std::vector<PgCartesianExactPosition> u;
    u.reserve(panels.size() * n);
    for (std::size_t i = 0; i < panels.size(); ++i) {
        const auto& panel = panels[i];
        for (std::size_t j = 0; j < n; ++j) {
            const auto x = q(panel.reference_coordinates()[j][0]);
            const Q jump = q(panel.translation()[j]) * shift(i);
            u.push_back({exact(f, x), exact(f, jump), exact(f, 2 * x - jump)});
        }
    }
    const auto displacement = take(system.apply({system.layout(), u}, limits, workspace, plan));
    std::vector<PgCartesianExactPosition> dual(system.original_rows().size());
    std::vector<Q> expected(panels.size());
    Q work{};
    REQUIRE(system.sources().size() == 6 * layers - 3);
    for (std::size_t i = 0; i < system.sources().size(); ++i) {
        CAPTURE(i);
        const auto& source = system.sources()[i];
        if (i == 3 * layers && mesh == 2)
            check_second_shift(system, source, panels.size() * n, limits, plan);
        std::size_t a = i, b = i;
        if (i >= 3 * layers) {
            const auto part = (i - 3 * layers) / (layers - 1), j = (i - 3 * layers) % (layers - 1);
            a = part * layers + j + (part == 2 ? 1 : 0);
            b = part * layers + j + (part == 2 ? 0 : 1);
        } else if (i >= 2 * layers)
            a = 2 * layers - 1;
        else if (i >= layers)
            a = i - layers;
        const Q difference = shift(a) - (i < layers ? Q{} : shift(b));
        const Q force = i + 1;
        expected.at(a) += force;
        if (i >= layers)
            expected.at(b) -= force;
        work += 3 * force * difference;
        // Each end has 2n cells across the width. The rib also covers every
        // intersected cell in the pad's longitudinal direction.
        const auto cells = 2 * mesh;
        const auto covered = std::max(core::Index{1}, cells / static_cast<core::Index>(layers));
        const auto strips = i < 2 * layers ? 1 : i < 3 * layers ? covered : cells;
        REQUIRE(source.overlaps == cells * strips);
        const Q per_cell = force / source.overlaps;
        core::Index count = 0;
        for (core::Index r = 0; r < source.rows; ++r) {
            const auto j = static_cast<std::size_t>(source.first_row + r);
            const auto& row = system.original_rows()[j];
            const auto& value = displacement.values()[j];
            const bool constant = row.field == PgCoefficientField::R && row.power == 0;
            CHECK(q(value[0]) == 0);
            CHECK(q(value[1]) == (constant ? difference : Q{}));
            CHECK(q(value[2]) == (constant ? -difference : Q{}));
            if (constant) {
                ++count;
                dual[j] = {exact(f, per_cell), exact(f, 2 * per_cell), exact(f, -per_cell)};
            }
        }
        CHECK(count == source.overlaps);
    }
    const auto reaction = take(system.transpose(dual, limits, workspace, plan));
    REQUIRE(reaction.size() == u.size());
    Q actual{};
    for (std::size_t i = 0; i < panels.size(); ++i) {
        std::array<Q, 3> resultant{};
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t d = 0; d < 3; ++d) {
                const auto index = i * n + j;
                const auto component = q(reaction.values()[index][d]);
                resultant[d] += q(panels[i].translation()[j]) * component;
                actual += q(u[index][d]) * component;
            }
        CHECK(resultant[0] == expected[i]);
        CHECK(resultant[1] == 2 * expected[i]);
        CHECK(resultant[2] == -expected[i]);
    }
    CHECK(actual == work);
    if (layers == 1)
        return;
    const auto last = panels.size() - 1;
    const auto reversed = PgFullTrace::prepare_flat_layers(
        panels[last - 1], panels[last], {limits, mesh == 1 ? 100000ULL : 1000000ULL}, workspace,
        plan);
    REQUIRE_FALSE(reversed);
    CHECK(reversed.error().code == core::FailureCode::GeometryInvalid);
}
enum class Check : std::uint8_t { Assembly, Response };
void verify(int twentieths, std::size_t layers, core::Index mesh, Check test = Check::Assembly) {
    CAPTURE(twentieths, layers, mesh);
    Fixture f;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    auto limits = query_limits();
    limits.maximum_scalar_operations = 5000000000ULL;
    limits.maximum_partition_visits = mesh == 4 ? 1000000000ULL : 500000000ULL;
    limits.algebra.maximum_value_bits = 65536;
    limits.algebra.maximum_work_bits = 262144;
    const Q h = Q{twentieths} / 20, depth = h / layers;
    const auto zero = f.r("0"), one = f.r("1");
    std::vector<PgPreparedPatch> panels;
    panels.reserve(3 * layers);
    for (std::size_t part = 0; part < 3; ++part) {
        for (std::size_t j = 0; j < layers; ++j) {
            const Q offset = (2 * j + 1) * depth / 2;
            if (part == 2)
                panels.push_back(
                    panel_at(Q{1} / 2, depth, 1 - h + offset, h / 2, true, workspace, plan, mesh));
            else
                panels.push_back(panel_at(part ? h : 1 - h, depth, part ? 1 - h : Q{},
                                          offset - h / 2, false, workspace, plan, mesh));
        }
    }
    std::vector<PgConstraintPatchBinding> patches;
    patches.reserve(panels.size());
    const bool layered_mesh = mesh == 2 && layers == 2 && test == Check::Response;
    // For the four-layer solve, give the tip patches the smallest physical IDs.
    // The registration, endpoint bindings, and nodal load order are unchanged.
    for (const auto& panel : panels) {
        const auto id = test == Check::Response && layers == 4 ? panels.size() - patches.size()
                                                               : patches.size() + 1;
        patches.emplace_back(numerics::PatchId{id}, panel);
    }
    const auto n = panels.front().reference_coordinates().size();
    for (const auto& panel : panels)
        REQUIRE(panel.reference_coordinates().size() == n);
    std::vector<PgFullTrace> faces;
    std::vector<PgConstraintTraceBinding> traces;
    faces.reserve(6 * layers - 3);
    traces.reserve(6 * layers - 3);
    const auto bind = [&](PgFullTrace trace, std::size_t a, std::optional<core::Index> b = {}) {
        REQUIRE(faces.size() < faces.capacity());
        faces.push_back(std::move(trace));
        // The multilayer response numbers layer interfaces first, then the rib and
        // finally the base ends. Keep physical ID order separate from registration.
        const auto index = faces.size();
        // In the two-layer refined solve, process the base ends before
        // attaching the rib. Only IDs change, never the order of the loads.
        constexpr std::array<std::size_t, 9> layered_ids{1, 2, 7, 6, 9, 8, 5, 4, 3};
        const auto id = layered_mesh                                 ? layered_ids.at(index - 1)
                        : test == Check::Response && layers > 1 && b ? 7 * layers - 2 - index
                                                                     : index;
        traces.emplace_back(PgConstraintId{id}, faces.back(), static_cast<core::Index>(a), b);
    };
    const PgTraceLimits caps{limits, mesh == 1 ? 100000ULL : 1000000ULL};
    for (std::size_t j = 0; j < layers; ++j) {
        const auto& a = panels[j];
        const auto start = vertical_edges(f, a, 0, 1);
        bind(take(PgFullTrace::prepare_support(a, edge_spans(start, zero, one),
                                               take(a.info()).identity, a.reference_coordinates(),
                                               caps, workspace, plan)),
             j);
    }
    for (std::size_t j = 0; j < layers; ++j) {
        const auto& a = panels[j];
        const auto& b = panels[layers + j];
        const auto right = vertical_edges(f, a, 1, 1), left = vertical_edges(f, b, 0, 1);
        bind(take(PgFullTrace::prepare(a, edge_spans(right, zero, one), b,
                                       edge_spans(left, zero, one), caps, workspace, plan)),
             j, static_cast<core::Index>(layers + j));
    }
    for (std::size_t j = 0; j < layers; ++j) {
        const auto top = 2 * layers - 1, rib = 2 * layers + j;
        const auto centre = exact(f, Q{2 * j + 1} / (2 * layers));
        bind(take(PgFullTrace::prepare_flat_branch(panels[top], PgFlatSurface::Upper, centre,
                                                   panels[rib], caps, workspace, plan)),
             top, static_cast<core::Index>(rib));
    }
    for (std::size_t part = 0; part < 3; ++part)
        for (std::size_t j = 0; j + 1 < layers; ++j) {
            const auto i = part * layers + j;
            const auto lower = part == 2 ? i + 1 : i, upper = part == 2 ? i : i + 1;
            bind(take(PgFullTrace::prepare_flat_layers(panels[lower], panels[upper], caps,
                                                       workspace, plan)),
                 lower, static_cast<core::Index>(upper));
        }
    REQUIRE(faces.size() == 6 * layers - 3);
    auto global =
        take(PgGlobalConstraints::prepare(patches, traces,
                                          {limits, panels.size(), traces.size(),
                                           (mesh == 4 && layers > 1 ? 18000ULL : 8192ULL) * layers,
                                           (mesh == 1 ? 500000ULL : 6000000ULL) * layers},
                                          workspace, plan));
    if (test == Check::Assembly) {
        verify_assembly(global, panels, layers, mesh, f, limits, workspace, plan);
        return;
    }
    REQUIRE((mesh == 1 || (mesh == 2 && layers <= 2)));
    REQUIRE((layers == 1 || layers == 2 || layers == 4));
    std::vector<PgCartesianExactPosition> load(3 * n * layers);
    // Integrate one uniform unit resultant across all end faces. For depth d
    // the mean of z^2/2 on [-5d/2,5d/2] is 25d^2/24.
    // The end is the +1 coordinate of the last of 2*mesh longitudinal cells.
    // Every width cell contributes 1/(2*mesh) times its local mean.
    for (std::size_t rib = 2 * layers; rib < 3 * layers; ++rib) {
        const auto& c = panels[rib];
        const auto* rank = take(take(c.conditioning().reference_basis())->rank());
        const auto rows = take(rank->rows());

        Q resultant{}, moment_y{}, moment_z{};
        for (std::size_t j = 0; j < n; ++j) {
            Q weight{};
            for (std::size_t i = 0; i < rows.size(); ++i) {
                const auto& row = rows[i];
                if (row.cell.first != 2 * mesh - 1 || row.powers.second % 2 ||
                    row.field == PgCoefficientField::P)
                    continue;
                const auto coeff = take(c.conditioning().coefficient(
                    {static_cast<core::Index>(j)}, static_cast<core::Index>(i), limits, plan));
                const Q scale =
                    row.field == PgCoefficientField::C ? Q{25} * depth * depth / 24 : Q{1};
                weight += q(coeff) * scale / (2 * mesh * (row.powers.second + 1));
            }
            load[rib * n + j][0] = exact(f, weight / layers);
            const auto force_x = q(load[rib * n + j][0]);
            resultant += force_x * q(c.translation()[j]);
            moment_y += force_x * q(c.reference_coordinates()[j][2]);
            moment_z -= force_x * q(c.reference_coordinates()[j][1]);
        }
        REQUIRE(resultant == Q{1} / layers);
        REQUIRE(moment_y == (1 + h) / (2 * layers));
        REQUIRE(moment_z == -Q{1} / (10 * layers));
    }
    const auto pivot_cap = mesh == 1 ? 400 * layers : 672U * layers;
    const auto factor_cap =
        mesh == 1 ? 100000 * layers * layers : 672ULL * 672ULL * layers * layers;
    auto chart_limits = limits;
    if (layered_mesh) {
        chart_limits.algebra.maximum_value_bits *= 4;
        chart_limits.algebra.maximum_work_bits *= 4;
    }
    auto chart = take(PgSparseChart::prepare(
        std::move(global), {chart_limits, pivot_cap, pivot_cap, factor_cap}, workspace, plan));
    const auto id = take(chart.identity());
    const auto law = take(PgShellElasticLaw::prepare(PgIsotropicElasticity{f.r("1000"), zero},
                                                     f.r("2"), limits, plan));
    // Regression counts for the supplied patch and face identifiers.
    const auto expected_rank = layered_mesh  ? 718U
                               : mesh == 2   ? 261U
                               : layers == 1 ? 131U
                               : layers == 2 ? 355U
                                             : 805U;
    REQUIRE(chart.pivots().size() == expected_rank);
    const auto order = 3 * (load.size() + chart.pivots().size());
    sparse_test::Fixture model(static_cast<core::Index>(order));
    namespace ls = numerics::linear;
    constexpr ls::UnitDimensions m{1}, force{1, 1, -2};
    for (std::size_t i = 0; i < order; ++i) {
        model.unknown_units[i] = i < 3 * load.size() ? m : force;
        model.residual_units[i] = i < 3 * load.size() ? force : m;
    }
    const auto scales = model.scales();
    const auto precision = model.precision();
    auto accuracy = sparse_test::accuracy();
    accuracy.absolute_tolerance = 1e-9;
    accuracy.componentwise_backward_tolerance = 1e-10;
    auto backend = sparse_test::limits(static_cast<core::Index>(order), 1);
    backend.backend_memory = ls::EstimateAdmission{profile};
    const auto gap = f.r("1", "1000000000"), balance = f.r("1", "100000000"),
               work = f.r("1", "100000000");
    PgFlatJointRequest request{scales,
                               precision,
                               accuracy,
                               backend,
                               core::RhsGeneration{21},
                               core::NumericalGeneration{22},
                               mesh == 1 ? 165000 * layers : 678384ULL * layers,
                               mesh == 1 ? 1000000 * layers : 4000000ULL * layers,
                               gap,
                               balance,
                               work};
    const bool corrected = mesh == 1 && layers == 2 && twentieths == 1;
    const PgFlatJointRefinement correction_ids{
        core::RhsGeneration{23}, core::NumericalGeneration{24}, core::NumericalGeneration{25}};
    if (corrected || mesh > 1 || layers == 4)
        request.refinement = correction_ids;
    const auto reject = [&](PgSparseChartIdentity identity, const auto& input,
                            const auto& parameters, const auto& arithmetic, std::uint64_t bytes) {
        core::ResourcePlan memory{bytes};
        const auto result = solve_pg_flat_joint_response(chart, input, law, {identity, load},
                                                         parameters, arithmetic, workspace, memory);
        REQUIRE_FALSE(result);
        return result.error().code;
    };
    if (corrected) {
        auto wrong = request;
        auto reused = correction_ids;
        reused.rhs = request.rhs;
        wrong.refinement = reused;
        CHECK(reject(id, patches, wrong, limits, profile) == core::FailureCode::InvalidInput);
        reused = correction_ids;
        reused.correction = reused.residual;
        wrong.refinement = reused;
        CHECK(reject(id, patches, wrong, limits, profile) == core::FailureCode::InvalidInput);
        reused.correction = core::NumericalGeneration{100};
        wrong.refinement = reused;
        CHECK(reject(id, patches, wrong, limits, profile) == core::FailureCode::InvalidInput);
        reused.correction = request.load_generation;
        wrong.refinement = reused;
        CHECK(reject(id, patches, wrong, limits, profile) == core::FailureCode::InvalidInput);
        const auto ambiguous = [&](const ls::Precision<double>& policy) {
            const PgFlatJointRequest unsupported{scales,
                                                 policy,
                                                 accuracy,
                                                 backend,
                                                 request.rhs,
                                                 request.load_generation,
                                                 request.maximum_native_entries,
                                                 request.maximum_kkt_entries,
                                                 gap,
                                                 balance,
                                                 work,
                                                 request.refinement};
            CHECK(reject(id, patches, unsupported, limits, profile) ==
                  core::FailureCode::PrecisionUnsupported);
        };
        auto projected = precision;
        projected.returned =
            ls::Binary64Projection{core::NumericalGeneration{100}, core::NumericalGeneration{101}};
        ambiguous(projected);
        const std::array checks{ls::ConsumerCheck{ls::CheckKind::Reaction, core::ObservationId{80},
                                                  core::ScopeId{90}, 1e-8}};
        ambiguous(model.precision(checks));
        wrong.refinement.reset();
        CHECK(reject(id, patches, wrong, limits, profile) ==
              core::FailureCode::PrecisionUnresolved);
        CHECK(take(chart.identity()) == id);
    }
    auto stale = id;
    stale.bytes[0] ^= std::byte{1};
    CHECK(reject(stale, patches, request, limits, profile) == core::FailureCode::StaleGeneration);
    auto foreign = patches;
    foreign.front().id = numerics::PatchId{31};
    CHECK(reject(id, foreign, request, limits, profile) == core::FailureCode::StaleGeneration);
    model.residual_units.back() = force;
    CHECK(reject(id, patches, request, limits, profile) == core::FailureCode::InvalidInput);
    model.residual_units.back() = m;
    auto stopped = limits;
    stopped.cancellation = requested_stop_token();
    CHECK(reject(id, patches, request, stopped, profile) == core::FailureCode::Cancelled);
    CHECK(reject(id, patches, request, limits, 0) == core::FailureCode::ResourceExceeded);
    auto small = request;
    small.maximum_native_entries = 1;
    CHECK(reject(id, patches, small, limits, profile) == core::FailureCode::ResourceExceeded);
    const auto single = std::span{patches}.first(1);
    auto free_patch = take(
        PgGlobalConstraints::prepare(single, {}, {limits, 1, 1, 8192, 200000}, workspace, plan));
    const auto unsupported = take(
        PgSparseChart::prepare(std::move(free_patch), {limits, 400, 400, 100000}, workspace, plan));
    const ls::Scales first{scales.unknown.first(3 * n), scales.residual.first(3 * n),
                           scales.unknown_units.first(3 * n), scales.residual_units.first(3 * n),
                           scales.context};
    const PgFlatJointRequest detached{
        first,  precision, accuracy, backend, request.rhs, request.load_generation,
        165000, 1000000,   gap,      balance, work};
    const auto unanchored = solve_pg_flat_joint_response(
        unsupported, single, law, {take(unsupported.identity()), std::span{load}.first(n)},
        detached, limits, workspace, plan);
    REQUIRE_FALSE(unanchored);
    CHECK(unanchored.error().code == core::FailureCode::RankUnresolved);
    CHECK(take(chart.identity()) == id);
    auto solve_limits = limits;
    if (mesh == 1 && layers == 1 && twentieths == 2) {
        // Round the earlier per-volume forecasts up to whole GiB. Charging
        // work-width slots for immutable matrices would reject these caps.
        std::get<ExactEstimateAdmission>(solve_limits.algebra.external_memory).bytes = 54ULL << 30;
        auto anchored = take(PgGlobalConstraints::prepare(
            single, std::span{traces}.first(1), {limits, 1, 1, 8192, 200000}, workspace, plan));
        auto anchored_chart = take(PgSparseChart::prepare(
            std::move(anchored), {limits, 400, 400, 100000}, workspace, plan));
        const auto size = 3 * (n + anchored_chart.pivots().size());
        sparse_test::Fixture plate(static_cast<core::Index>(size));
        for (std::size_t i = 0; i < size; ++i) {
            plate.unknown_units[i] = i < 3 * n ? m : force;
            plate.residual_units[i] = i < 3 * n ? force : m;
        }
        const auto local_scales = plate.scales();
        const auto local_precision = plate.precision();
        const PgFlatJointRequest local{
            local_scales, local_precision, accuracy, backend, request.rhs, request.load_generation,
            165000,       1000000,         gap,      balance, work};
        auto local_limits = limits;
        std::get<ExactEstimateAdmission>(local_limits.algebra.external_memory).bytes = 32ULL << 30;
        // Give the solve its own plan, excluding the support and chart preparation.
        // This is a regression cap for the unloaded plate, not a Case limit.
        core::ResourcePlan local_memory{std::uint64_t{64} << 20};
        const auto same = take(anchored_chart.identity());
        const auto unloaded = take(solve_pg_flat_joint_response(
            anchored_chart, single, law, {same, std::span{load}.first(n)}, local, local_limits,
            workspace, local_memory));
        CAPTURE(local_memory.allocated_bytes());
        REQUIRE(unloaded.displacement_metres.size() == n);
        REQUIRE(unloaded.reaction_newtons.size() == n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t d = 0; d < 3; ++d) {
                CHECK(unloaded.displacement_metres.values()[i][d].sign() == 0);
                CHECK(unloaded.reaction_newtons.values()[i][d].sign() == 0);
            }
        CHECK(take(anchored_chart.identity()) == same);
    }
    if (mesh == 2) {
        // Recovered work can combine denominators from all four times as many cells.
        solve_limits.algebra.maximum_value_bits *= 4;
        solve_limits.algebra.maximum_work_bits *= 4;
    }
    auto solved = solve_pg_flat_joint_response(chart, patches, law, {id, load}, request,
                                               solve_limits, workspace, plan);
    if (!solved) {
        const auto& resources = solved.error().details.resources;
        if (resources) {
            CAPTURE(resources->kind, resources->required, resources->observed);
            REQUIRE(solved.has_value());
        }
    }
    const auto response = take(std::move(solved));
    CAPTURE(plan.allocated_bytes(), response.initial_solution.certificate().refinements(),
            response.correction.has_value(), response.constraint_work_joules.numerator_bits(),
            response.constraint_work_joules.denominator_bits(),
            response.twice_strain_energy_joules.numerator_bits(),
            response.twice_strain_energy_joules.denominator_bits());
    CHECK(response.chart == id);
    if (mesh == 1 && layers <= 2)
        REQUIRE(response.correction.has_value() == corrected);
    if (response.correction) {
        const auto& certificate = response.correction->certificate();
        CHECK(certificate.rhs_generation() == core::RhsGeneration{23});
        CHECK(certificate.rhs_buffer_generation() == core::NumericalGeneration{24});
        CHECK(response.correction->values().generation() == core::NumericalGeneration{25});
        CHECK(certificate.refinements() + response.initial_solution.certificate().refinements() +
                  1 <=
              backend.maximum_refinements);
    }
    REQUIRE(response.displacement_metres.size() == load.size());
    REQUIRE(response.reaction_newtons.size() == load.size());
    const auto& original = chart.original();
    REQUIRE(response.original_multipliers_newtons.size() == original.original_rows().size());
    REQUIRE(response.gap_metres.size() == original.original_rows().size());
    REQUIRE(response.pivot_row_divisors.size() == chart.pivots().size());
    if (response.correction) {
        const auto word = [](const ls::Solution<double>& answer, std::size_t j) -> Q {
            const auto& values = answer.values().storage();
            if (const auto* binary = std::get_if<numerics::Binary64<double>>(&values))
                return Q{binary->values.values()[j]};
            const auto& pair = std::get<numerics::TwoWord<double>>(values);
            return Q{pair.hi.values()[j]} + Q{pair.lo.values()[j]};
        };
        const auto sum = [&](std::size_t j) {
            return word(response.initial_solution, j) + word(*response.correction, j);
        };
        const auto native = 3 * load.size();
        CAPTURE(response.initial_solution.certificate().refinements(),
                response.correction->certificate().refinements());
        for (std::size_t j = 0; j < native; ++j)
            CHECK(q(response.displacement_metres.values()[j / 3][j % 3]) == sum(j));
        for (std::size_t i = 0; i < chart.pivots().size(); ++i) {
            const auto position = static_cast<std::size_t>(chart.pivots()[i].original_row);
            for (std::size_t d = 0; d < 3; ++d) {
                const auto& multiplier =
                    response.original_multipliers_newtons.values()[position][d];
                CHECK(q(multiplier) * q(response.pivot_row_divisors.values()[i]) ==
                      -sum(native + 3 * i + d));
            }
        }
    }
    const auto& reaction = response.reaction_newtons;
    const auto& u = response.displacement_metres;
    using Triple = std::array<Q, 3>;
    std::vector<Triple> combined(load.size());
    Q joint_work{}, external{}, max_gap{}, max_residual{};
    const auto check = [&](const Q& x) { CHECK(abs(x) < q(balance)); };
    std::array<Triple, 3> forces{}, moments{};
    for (std::size_t s = 0; s < original.sources().size(); ++s) {
        const auto& source = original.sources()[s];
        const bool internal = s >= 3 * layers;
        if (internal || s % layers == 0) {
            forces = {};
            moments = {};
        }
        Q face_work{};
        for (core::Index j = 0; j < source.rows; ++j) {
            const auto row = source.first_row + j;
            const auto index = static_cast<std::size_t>(row);
            Triple g{};
            for (const auto& entry : take(original.row(row))) {
                const auto i = static_cast<std::size_t>(entry.column);
                const auto panel = i / n, local = i % n;
                const auto& patch = patches.at(panel).patch;
                const auto& position = patch.reference_coordinates()[local];
                for (std::size_t d = 0; d < 3; ++d) {
                    const Q f_i = q(entry.coefficient) *
                                  q(response.original_multipliers_newtons.values()[index][d]);
                    combined[i][d] += f_i;
                    g[d] += q(entry.coefficient) * q(u.values()[i][d]);
                    face_work += q(u.values()[i][d]) * f_i;
                    forces.at(panel / layers)[d] += q(patch.translation()[local]) * f_i;
                    moments.at(panel / layers)[(d + 1) % 3] += q(position[(d + 2) % 3]) * f_i;
                    moments.at(panel / layers)[(d + 2) % 3] -= q(position[(d + 1) % 3]) * f_i;
                }
            }
            for (std::size_t d = 0; d < 3; ++d) {
                CHECK(g[d] == q(response.gap_metres.values()[index][d]));
                max_gap = std::max(max_gap, Q{abs(g[d])});
                joint_work += g[d] * q(response.original_multipliers_newtons.values()[index][d]);
            }
        }
        CHECK(abs(face_work) < q(work));
        if (!internal && (s + 1) % layers != 0)
            continue;
        // Layer interfaces are internal to a single part and have zero resultant.
        // Cut the structure at each joint and balance the uniform +x tip force.
        for (std::size_t j = 0; j < 3; ++j) {
            const int sign = internal ? 0 : s / layers == j ? -1 : s / layers == j + 1 ? 1 : 0;
            check(forces[j][0] - sign);
            check(forces[j][1]);
            check(forces[j][2]);
            check(moments[j][0]);
            check(moments[j][1] - sign * (1 + h) / 2);
            check(moments[j][2] + sign * Q{1} / 10);
        }
    }
    REQUIRE(response.imbalance_newtons.size() == load.size());
    for (std::size_t i = 0; i < load.size(); ++i)
        for (std::size_t d = 0; d < 3; ++d) {
            CHECK(combined[i][d] == q(reaction.values()[i][d]));
            external += q(load[i][d]) * q(u.values()[i][d]);
            max_residual =
                std::max(max_residual, Q{abs(q(response.imbalance_newtons.values()[i][d]))});
        }
    CHECK(external == q(response.load_work_joules));
    CHECK(joint_work == q(response.constraint_work_joules));
    CHECK(max_gap < q(gap));
    CHECK(max_residual < q(balance));
    CHECK(abs(external - q(response.twice_strain_energy_joules)) < q(work));
    const auto expected =
        pg_fold::layer_response(twentieths, static_cast<int>(layers), static_cast<int>(mesh));
    CHECK(expected.gap < 1e-9);
    CHECK(expected.residual < 1e-8);
    const auto tip = external.convert_to<double>();
    const auto difference = std::abs(tip / expected.tip - 1);
    CAPTURE(tip, expected.tip, difference, max_gap.convert_to<double>(),
            max_residual.convert_to<double>(), joint_work.convert_to<double>());
    CHECK(difference < 1e-8);
    CHECK(take(chart.identity()) == id);
}

TEST_CASE("Three flat patches return a qualified static KKT response",
          "[V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][N4-04][N4-05][verification][negative]") {
    for (const int h : {1, 2})
        verify(h, 1, 1, Check::Response);
}

TEST_CASE(
    "Folded layers preserve every original jump and dual resultant",
    "[pg-layer-assembly][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][verification][negative]") {
    for (const int h : {1, 2})
        for (const std::size_t l : {2U, 4U})
            verify(h, l, 1);
}

TEST_CASE("Folded surfaces transfer constraint work at n=2 and h=1/20 m",
          "[pg-refined][pg-n2-h1][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][verification]") {
    for (const std::size_t count : {1U, 2U, 4U})
        verify(1, count, 2);
}

TEST_CASE("Folded surfaces transfer constraint work at n=2 and h=2/20 m",
          "[pg-refined][pg-n2-h2][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][verification]") {
    for (const std::size_t count : {1U, 2U, 4U})
        verify(2, count, 2);
}

TEST_CASE("Folded surfaces transfer constraint work at n=4 and h=1/20 m",
          "[pg-refined][pg-n4-h1][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][verification]") {
    verify(1, 1, 4);
}

TEST_CASE("Folded surfaces transfer constraint work at n=4 and h=2/20 m",
          "[pg-refined][pg-n4-h2][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][verification]") {
    verify(2, 1, 4);
}
TEST_CASE("Folded surfaces transfer constraint work at n=4 with 2 layers and h=1/20 m",
          "[pg-refined][pg-n4-l2-h1][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][verification]["
          "negative]") {
    verify(1, 2, 4);
}

TEST_CASE("Folded surfaces transfer constraint work at n=4 with 2 layers and h=2/20 m",
          "[pg-refined][pg-n4-l2-h2][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][verification]["
          "negative]") {
    verify(2, 2, 4);
}

TEST_CASE("Folded surfaces transfer constraint work at n=4 with 4 layers and h=1/20 m",
          "[pg-refined][pg-n4-l4-h1][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][verification]["
          "negative]") {
    verify(1, 4, 4);
}

TEST_CASE("Folded surfaces transfer constraint work at n=4 with 4 layers and h=2/20 m",
          "[pg-refined][pg-n4-l4-h2][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][verification]["
          "negative]") {
    verify(2, 4, 4);
}

TEST_CASE("Folded panels recover the equilibrium of the n=2 mesh at h=1/20 m",
          "[pg-refined][pg-n2-response-h1][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][N4-04]["
          "N4-05][verification][negative]") {
    verify(1, 1, 2, Check::Response);
}

TEST_CASE("Folded panels recover the equilibrium of the n=2 mesh at h=2/20 m",
          "[pg-refined][pg-n2-response-h2][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][N4-04]["
          "N4-05][verification][negative]") {
    verify(2, 1, 2, Check::Response);
}

TEST_CASE("Folded panels recover the equilibrium of four layers at h=1/20 m",
          "[pg-refined][pg-l4-response-h1][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][N4-04]["
          "N4-05][verification][negative]") {
    verify(1, 4, 1, Check::Response);
}

TEST_CASE("Folded panels recover the equilibrium of four layers at h=2/20 m",
          "[pg-refined][pg-l4-response-h2][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][N4-04]["
          "N4-05][verification][negative]") {
    verify(2, 4, 1, Check::Response);
}

TEST_CASE("Folded panels in two layers recover reactions across all original interfaces",
          "[pg-two-response][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][N4-04][N4-05]["
          "verification][negative]") {
    verify(2, 2, 1, Check::Response);
}
TEST_CASE("Original residual corrects the thinner two-layer response",
          "[pg-refinement][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][N4-04][N4-05]["
          "verification][negative]") {
    verify(1, 2, 1, Check::Response);
}

TEST_CASE("Refined pairs of layers recover the thinner folded joint response",
          "[pg-refined][pg-n2-l2-response-h1][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][N4-04]"
          "[N4-05][verification][negative]") {
    verify(1, 2, 2, Check::Response);
}
TEST_CASE("Refined pairs of layers recover the thicker folded joint response",
          "[pg-refined][pg-n2-l2-response-h2][V-PG][V-JOINT][CN-D01][CN-D03][CN-D07][CN-D08][N4-04]"
          "[N4-05][verification][negative]") {
    verify(2, 2, 2, Check::Response);
}

TEST_CASE("Integer elimination preserves the original sparse LU multipliers",
          "[pg-scaled-row][N4-04][CN-D08][verification][negative]") {
    using Entry = PgTraceSparseEntry;
    Fixture f;
    core::ResourcePlan plan{profile};
    {
        const auto limits = query_limits();
        core::ResourcePlan empty{0};
        ReferenceArithmetic no_space{limits, empty};
        no_space.admit();
        PgScaledElimination work;
        REQUIRE_FALSE(work.prepare(no_space, 4, 2, 4));
        CHECK(empty.allocated_bytes() == 0);
        ReferenceArithmetic narrow{limits, plan};
        narrow.admit();
        std::get<ExactEstimateAdmission>(narrow.leaf_limits.external_memory).bytes =
            narrow.external_integer_payload(4);
        REQUIRE_FALSE(work.prepare(narrow, 4, 2, 4));
        CHECK(plan.allocated_bytes() == 0);
    }
    const auto reduce = [&](const PgReferenceLimits& limits, bool large, bool dependent) {
        ReferenceArithmetic math{limits, plan};
        math.admit();
        PgScaledElimination work;
        REQUIRE(work.prepare(math, 4, 2, 4));
        // Pivot order is 1 then 0. The second elimination cancels column 0.
        const std::array<Entry, 2> one{{{1, f.r("-1", "6")}, {2, f.r("1", "2")}}};
        const std::array<Entry, 2> zero{{{0, f.r("2", "9")}, {2, f.r("1", "3")}}};
        const auto upper = [&](std::size_t i) {
            return std::span<const Entry>{i == 0 ? one : zero};
        };
        constexpr std::array<core::Index, 4> owners{1, 0, -1, -1};
        std::array<Entry, 4> row{
            {{0, f.r("1", "3")}, {1, f.r("-1", "4")}, {2, f.r("5", "4")}, {3, f.r("5", "2")}}};
        if (!dependent)
            row[2] = {3, large ? f.r("1152921504606846976") : f.r("5", "2")};
        std::size_t count = 0, size = 3;
        std::array<Entry, 2> lower;
        const bool ok = work.reduce(math, row, size, lower, count, owners, upper);
        if (large) {
            REQUIRE_FALSE(ok);
            CHECK(count == 0);
            CHECK(size == 3);
            CHECK(q(row[0].coefficient) == Q{1} / 3);
            CHECK(q(row[1].coefficient) == -Q{1} / 4);
            CHECK(q(row[2].coefficient) == Q{1152921504606846976LL});
            // Now the conversion fits, but the first elimination does not.
            // The tentative multiplier must not be published on retry.
            row[2].coefficient = f.r("576460752303423488");
            REQUIRE_FALSE(work.reduce(math, row, size, lower, count, owners, upper));
            CHECK(count == 0);
            CHECK(q(lower[0].coefficient) == Q{3} / 2);
            CHECK(size == 3);
            CHECK(q(row[0].coefficient) == Q{1} / 3);
            CHECK(q(row[1].coefficient) == -Q{1} / 4);
            CHECK(q(row[2].coefficient) == Q{576460752303423488LL});
            return;
        }
        REQUIRE(ok);
        REQUIRE(count == 2);
        for (std::size_t k = 0; k < count; ++k) {
            CHECK(lower[k].column == static_cast<core::Index>(k));
            CHECK(q(lower[k].coefficient) == Q{3} / 2);
        }
        if (dependent) {
            CHECK(size == 0);
            // -U[0] + 2 U[1] is dependent too. Neither the pivot scratch
            // nor either uncommitted multiplier needs another allocation.
            const auto repeat = [&] {
                row[0] = {0, f.r("4", "9")};
                row[1] = {1, f.r("1", "6")};
                row[2] = {2, f.r("1", "6")};
                size = 3;
                count = 0;
                const auto before = plan.allocated_bytes();
                REQUIRE(work.reduce(math, row, size, lower, count, owners, upper));
                CHECK(size == 0);
                REQUIRE(count == 2);
                CHECK(q(lower[0].coefficient) == -1);
                CHECK(q(lower[1].coefficient) == 2);
                return plan.allocated_bytes() - before;
            };
            const auto retained = repeat();
            CHECK(retained == 0);
            // Once the multiplier is published the new row must obtain
            // fresh storage and leave the earlier factor intact.
            auto published = std::move(lower[0]);
            const auto replaced = repeat();
            CHECK(replaced == sizeof(RationalStorage));
            CHECK(q(published.coefficient) == -1);
            return;
        }
        REQUIRE(size == 2);
        CHECK(row[0].column == 2);
        CHECK(q(row[0].coefficient) == -Q{5} / 4);
        CHECK(row[1].column == 3);
        CHECK(q(row[1].coefficient) == Q{5} / 2);
    };
    auto limits = query_limits();
    reduce(limits, false, false);
    reduce(limits, false, true);
    // A 64-bit allowance for common integer work is too small. Preserve
    // the row so the caller can repeat elimination with ordinary fractions.
    limits.algebra.maximum_work_bits = 64 + 2 * IntegerBackend::limb_bits;
    limits.algebra.maximum_value_bits = 64;
    reduce(limits, true, false);
}

TEST_CASE("An earlier surface polynomial certifies a row only across its full column union",
          "[pg-translated-row][V-PG][V-JOINT][N4-04][CN-D08][verification][negative]") {
    using Entry = PgTraceSparseEntry;
    Fixture f;
    core::ResourcePlan plan{profile};
    auto limits = query_limits();
    ReferenceArithmetic math{limits, plan};
    math.admit();
    // Column 0 has 1/3 - u/2 + u^2/6, so the shifted constant vanishes.
    // Column 1 has 3u/4 and column 5 has -u^2/3.
    const std::array<Entry, 1> a{{{0, f.r("1", "3")}}};
    const std::array<Entry, 2> b{{{0, f.r("-1", "2")}, {1, f.r("3", "4")}}};
    const std::array<Entry, 2> c{{{0, f.r("1", "6")}, {5, f.r("-1", "3")}}};
    std::array<Entry, 2> constant{{{1, f.r("3", "2")}, {5, f.r("-4", "3")}}};
    const std::array<Entry, 3> linear{
        {{0, f.r("1", "6")}, {1, f.r("3", "4")}, {5, f.r("-4", "3")}}};
    CHECK(translated_quadratic_row(math, constant, a, b, c));
    CHECK(translated_quadratic_row(math, linear, b, {}, c));
    CHECK_FALSE(translated_quadratic_row(math, PgSurfaceRow{constant}.first(1), a, b, c));
    CHECK_FALSE(translated_quadratic_row(math, constant, a, b, PgSurfaceRow{c}.first(1)));
    constant[1].coefficient = f.r("-40000000000000001", "30000000000000000");
    CHECK_FALSE(translated_quadratic_row(math, constant, a, b, c));
    // A relation may be true but too wide to certify. The caller then performs LU.
    const std::array<Entry, 1> wide{{{0, f.r("1", "1152921504606846976")}}};
    const std::array<Entry, 1> twice{{{0, f.r("1", "576460752303423488")}}};
    CHECK(translated_quadratic_row(math, twice, {}, wide, {}));
    auto restricted = limits;
    restricted.algebra.maximum_work_bits = 64 + 2 * IntegerBackend::limb_bits;
    restricted.algebra.maximum_value_bits = 64;
    ReferenceArithmetic narrow{restricted, plan};
    narrow.admit();
    CHECK_FALSE(translated_quadratic_row(narrow, twice, {}, wide, {}));

    // Absolute weight sum 64 requires seven extra bits. This bound
    // applies even to equal and opposite pairs with zero exact sum.
    const std::array<Entry, 1> small{{{0, f.r("1", "8192")}}};
    const std::array<Entry, 1> large{{{0, f.r("1", "16384")}}};
    const PgSurfaceRow x{small}, y{large};
    const std::array weights{16, -16, 16, -16};
    CHECK(surface_identity(narrow, std::array{x, x, x, x}, weights));
    CHECK_FALSE(surface_identity(narrow, std::array{x, x, y, y}, weights));
    CHECK(surface_identity(math, std::array{x, x, y, y}, weights));
}

TEST_CASE("The resting tangent integrates each Cartesian pair on a rotated flat panel",
          "[pg-joint-rest][V-PG][V-JOINT][SI-D05][N4-04][verification]") {
    Fixture f;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    const auto limits = query_limits();
    const auto patch = panel_at(Q{1} / 2, Q{1} / 10, Q{1} / 2, Q{1} / 20, true, workspace, plan);
    const auto placement = take(PgFlatPlacement::prepare(
        patch, {take(patch.info()).identity, patch.reference_coordinates()}, limits, plan));
    const auto state = take(placement.gradient(patch, 0, limits, plan));
    const auto moments = take(PgFlatMoments::prepare(limits, plan));
    constexpr std::array<core::Index, 4> columns{0, 1, 2, 54};
    constexpr std::size_t n = 3 * columns.size(), count = n * (n + 1) / 2;
    const auto basis =
        take(PgFlatOriginalBasisVolume::prepare(patch, state, columns, limits, plan));
    // Direct prism integration of products of derivatives, independent
    // of the packed constitutive tables and integer contraction.
    const auto factorial = [](unsigned degree) {
        Q result{1};
        for (unsigned j = 2; j <= degree; ++j)
            result *= j;
        return result;
    };
    std::array<std::array<Q, n>, n> gram{};
    for (std::size_t i = 0; i < columns.size(); ++i)
        for (std::size_t j = i; j < columns.size(); ++j)
            for (const auto& x : take(basis.gradient(i)))
                for (const auto& y : take(basis.gradient(j))) {
                    const auto a = x.u + y.u, b = x.v + y.v;
                    const Q integral = q(state.jacobian_cubic_metres) * factorial(a) *
                                       factorial(b) /
                                       (factorial(a + b + 2) * (x.depth + y.depth + 1));
                    for (unsigned r = 0; r < 3; ++r)
                        for (unsigned s = 0; s < 3; ++s)
                            gram[3 * i + r][3 * j + s] +=
                                integral * q(x.physical[r]) * q(y.physical[s]);
                }
    auto scratch = take(PgFlatNativeTangentWorkspace::prepare(count, limits, plan));
    const auto check = [&](const Q& lambda, const Q& mu, std::uint64_t upper) {
        const auto l = exact(f, lambda), twice = exact(f, 2 * mu);
        const auto kernel =
            take(PgFlatTangentMoments::prepare_viscosity(moments, {l, twice}, state, limits, plan));
        auto triangle = take(kernel.assemble_native(basis, count, limits, plan,
                                                    PgFlatTangentAssembly::Exact, &scratch));
        CHECK(triangle.work.scalar_operations <= upper);
        if (mu == 0)
            CHECK(triangle.work.allocated_owned_payload_bytes == 0);
        std::size_t used = 0;
        for (std::size_t column = 0; column < n; ++column)
            for (std::size_t row = 0; row <= column; ++row) {
                const auto i = row - row % 3, j = column - column % 3;
                Q value = lambda * gram[row][column] + mu * gram[i + column % 3][j + row % 3];
                if (row % 3 == column % 3)
                    for (unsigned k = 0; k < 3; ++k)
                        value += mu * gram[i + k][j + k];
                if (value == 0)
                    continue;
                REQUIRE(used < triangle.entries().size());
                const auto& entry = triangle.entries()[used++];
                CHECK(entry.row == 3 * columns[row / 3] + static_cast<core::Index>(row % 3));
                CHECK(entry.column ==
                      3 * columns[column / 3] + static_cast<core::Index>(column % 3));
                CHECK(q(entry.newtons_per_metre) == value);
            }
        CHECK(used == triangle.entries().size());
        if (lambda != 0 || mu != 0)
            CHECK(used > 0);
        const auto recycled = scratch.recycle(std::move(triangle));
        REQUIRE(recycled);
    };
    check(-1, Q{3} / 2, 27471);
    check(2, 0, 16664);
    check(0, 0, 312);
    check(0, 1, 20816);
}
} // namespace
