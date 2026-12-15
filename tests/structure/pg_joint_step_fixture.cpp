#include "pg_beam_mixed_input.hpp"
#include "pg_flat_elastic_action.hpp"
#include "pg_joint_step.hpp"

namespace {
using namespace pg_mixed_input;
using Point = std::array<Q, 3>;
constexpr std::array<int, 9> gradient{10, 2, -3, 4, -6, 1, 2, -1, 8};
Vector exact(Fixture& f, const Point& v) {
    Vector out;
    for (std::size_t i = 0; i < 3; ++i)
        out[i] = rat(f, numerator(v[i]), denominator(v[i]));
    return out;
}
PgPreparedPatch panel(Fixture& f, bool right, core::Workspace& workspace,
                      core::ResourcePlan& plan) {
    const auto zero = f.r("0"), width = f.r("5"), scale = f.r("1", "5");
    const ExactChartPolynomial flat;
    f.graph = take(PgGraph::prepare({zero, width, zero, flat, 1, PgGraphConvention::Version1},
                                    {exact_limits(), 64, {}}, f.input_plan));
    for (auto& h : f.heights)
        h = f.r("1", right ? "20" : "10");
    std::array<ExactRational, 9> rotation;
    for (auto i : {0U, 4U, 8U})
        rotation[i] = f.r("1");
    Vector origin{};
    if (right)
        origin[0] = f.r("1");
    return patch(f, {rotation, origin, scale}, workspace, plan);
}
Q power(const Q& x, unsigned n) {
    Q value{1};
    for (unsigned i = 0; i < n; ++i)
        value *= x;
    return value;
}
Q moment(const Q& half, unsigned n) {
    return n % 2 == 0 ? 2 * power(half, n + 1) / (n + 1) : Q{};
}
struct Plate {
    pg_mixed::Model model;
    std::vector<Vector> displacement, reaction;
    std::vector<Point> applied;
};
Plate prepare_plate(Fixture& f, const PgPreparedPatch& patch, bool right,
                    const PgReferenceLimits& limits, core::ResourcePlan& plan) {
    using namespace uvlas::structure::detail;
    const auto ref = patch.reference_coordinates();
    const auto n = ref.size();
    Plate plate;
    plate.applied.resize(n);
    auto& data = plate.model;
    data.reference.resize(static_cast<Eigen::Index>(n), 3);
    for (std::size_t i = 0; i < n; ++i) {
        Point u{};
        for (std::size_t j = 0; j < 3; ++j) {
            data.reference(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) =
                value(ref[i][j]);
            for (std::size_t k = 0; k < 3; ++k)
                u[j] += gradient[j * 3 + k] * q(ref[i][k]) / 1000;
        }
        plate.displacement.push_back(exact(f, u));
    }
    const auto law = take(PgShellElasticLaw::prepare(PgIsotropicElasticity{f.r("1000"), f.r("0")},
                                                     f.r("2"), limits, plan));
    const auto moments = take(PgFlatMoments::prepare(limits, plan));
    const auto id = take(patch.info()).identity;
    const auto reference = take(PgFlatPlacement::prepare(patch, {id, ref}, limits, plan));
    const auto direction =
        take(PgFlatPlacement::prepare_direction(patch, {id, plate.displacement}, limits, plan));
    std::vector<Point> action(n);
    const auto volumes = take(partition(patch).volumes());
    for (std::size_t i = 0; i < volumes.size(); ++i) {
        const auto k = static_cast<core::Index>(i);
        const auto state = take(reference.gradient(patch, k, limits, plan));
        const auto probe = take(direction.gradient(patch, k, limits, plan));
        const auto evaluated = take(integrate_pg_flat_original_elastic_action(
            patch, moments, law, state, &probe, limits, plan));
        if (!evaluated.original_tangent_action) {
            FAIL("missing elastic tangent");
            return {};
        }
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t axis = 0; axis < 3; ++axis)
                action[j][axis] += q(evaluated.original_tangent_action->values()[j][axis]);
    }
    const auto* rank = take(take(patch.conditioning().reference_basis())->rank());
    const auto rows = take(rank->rows());
    // Each local cell spans 0.5 m by 0.1 m. Its depth variable is
    // physical z divided by the 0.2 m reference length. Only the middle
    // 0.05 m of the thick side transfers traction to the thin plate.
    const Q half = right ? Q{1} / 8 : Q{1} / 4;
    std::vector<Point> joint(n);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& row = rows[i];
        const auto a = static_cast<unsigned>(row.powers.first),
                   b = static_cast<unsigned>(row.powers.second),
                   c = static_cast<unsigned>(row.field);
        const auto side_x = row.cell.first == 0 ? -1 : 1, side_y = row.cell.second == 0 ? -1 : 1;
        const Q scale = c == 2 ? Q{1} / 2 : Q{1};
        const Q edge = scale * side_x * power(side_x, a) * moment(1, b) / 100;
        const Q contact = side_x == (right ? -1 : 1) ? edge * moment(Q{1} / 8, c) : Q{};
        const Point face{edge * moment(half, c),
                         scale * side_y * power(side_y, b) * moment(1, a) * moment(half, c) / 20,
                         scale * (power(half, c) - power(-half, c)) * moment(1, a) * moment(1, b) /
                             80};
        pg_mixed::V coefficients(data.reference.rows());
        for (std::size_t j = 0; j < n; ++j) {
            const auto entry = take(patch.conditioning().coefficient(
                {static_cast<core::Index>(j)}, static_cast<core::Index>(i), limits, plan));
            const auto& coeff = q(entry);
            coefficients[static_cast<Eigen::Index>(j)] = value(entry);
            if (coeff == 0)
                continue;
            for (std::size_t d = 0; d < 3; ++d) {
                for (std::size_t k = 0; k < 3; ++k)
                    plate.applied[j][d] +=
                        coeff * face[k] * (gradient[3 * d + k] + gradient[3 * k + d]) / 2;
                joint[j][d] += coeff * contact * (gradient[3 * d] + gradient[d]) / 2;
            }
        }
        if (!coefficients.isZero(0.))
            data.basis.push_back({a, b, c,
                                  static_cast<unsigned>(2 * row.cell.first + row.cell.second),
                                  std::move(coefficients)});
    }
    Point resultant{};
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            CHECK(action[i][j] == plate.applied[i][j]);
            plate.applied[i][j] -= joint[i][j];
            resultant[j] += q(patch.translation()[i]) * joint[i][j];
        }
        plate.reaction.push_back(exact(f, joint[i]));
    }
    for (std::size_t j = 0; j < 3; ++j)
        CHECK(resultant[j] == Q(right ? -1 : 1) * (gradient[3 * j] + gradient[j]) / 200);
    return plate;
}
TEST_CASE("A thickness step transmits surface traction only on the common depth",
          "[pg-joint-step][V-JOINT][V-PG][CN-D01][CN-D03][CN-D07][verification]") {
    Fixture f, g;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    const auto a = panel(f, false, workspace, plan), b = panel(g, true, workspace, plan);
    auto limits = query_limits();
    limits.maximum_scalar_operations = 300000000;
    limits.maximum_partition_visits = 100000000;
    limits.algebra.maximum_value_bits = 65536;
    limits.algebra.maximum_work_bits = 262144;
    const auto one = f.r("1"), zero = f.r("0");
    const auto start = vertical_edges(f, a, 0, 1), end = vertical_edges(f, a, 1, 1),
               tip = vertical_edges(g, b, 0, 1);
    const auto support = edge_spans(start, zero, one), a_face = edge_spans(end, zero, one),
               b_face = edge_spans(tip, zero, one);
    auto left = prepare_plate(f, a, false, limits, plan),
         right = prepare_plate(g, b, true, limits, plan);
    const auto joint =
        take(PgFullTrace::prepare(a, a_face, b, b_face, {limits, 100000}, workspace, plan));
    REQUIRE(joint.overlaps().size() == 2);
    for (const auto& span : joint.overlaps()) {
        for (const auto* bound : {&span.left_depth.lower_first, &span.left_depth.lower_last})
            CHECK(q(*bound) == Q(-1) / 20);
        for (const auto* bound : {&span.left_depth.upper_first, &span.left_depth.upper_last})
            CHECK(q(*bound) == Q(1) / 20);
        for (const auto* bound : {&span.right_depth.lower_first, &span.right_depth.lower_last})
            CHECK(q(*bound) == Q(-1) / 40);
        for (const auto* bound : {&span.right_depth.upper_first, &span.right_depth.upper_last})
            CHECK(q(*bound) == Q(1) / 40);
    }
    const auto root = take(PgFullTrace::prepare_support(
        a, support, take(a.info()).identity, left.displacement, {limits, 100000}, workspace, plan));
    const std::array patches{PgConstraintPatchBinding{numerics::PatchId{1}, a},
                             PgConstraintPatchBinding{numerics::PatchId{2}, b}};
    const std::array traces{PgConstraintTraceBinding{PgConstraintId{1}, root, 0, {}},
                            PgConstraintTraceBinding{PgConstraintId{2}, joint, 0, core::Index{1}}};
    auto global = take(PgGlobalConstraints::prepare(patches, traces, {limits, 2, 2, 8192, 200000},
                                                    workspace, plan));
    const auto chart = take(
        PgSparseChart::prepare(std::move(global), {limits, 400, 400, 100000}, workspace, plan));
    const auto id = take(chart.identity());
    const auto face = [](Plate& plate, const auto& patch) {
        const auto n = plate.model.reference.rows();
        pg_step::Face out{std::move(plate.model), pg_mixed::M(n, 3), pg_mixed::M(n, 3),
                          pg_mixed::M(n, 3)};
        out.model.translation.resize(n);
        for (Eigen::Index i = 0; i < n; ++i) {
            const auto k = static_cast<std::size_t>(i);
            out.model.translation[i] = value(patch.translation()[k]);
            for (Eigen::Index j = 0; j < 3; ++j) {
                const auto d = static_cast<std::size_t>(j);
                out.displacement(i, j) = value(plate.displacement[k][d]);
                out.external(i, j) = plate.applied[k][d].convert_to<double>();
                out.reaction(i, j) = value(plate.reaction[k][d]);
            }
        }
        return out;
    };
    const auto l = face(left, a), r = face(right, b);
    pg_mixed::M trace(static_cast<Eigen::Index>(chart.pivots().size()),
                      l.model.reference.rows() + r.model.reference.rows());
    const auto selected = independent_rows(chart, trace);
    REQUIRE(selected.rows.size() == chart.pivots().size());
    pg_step::check(l, r, trace);
    left.displacement.insert(left.displacement.end(),
                             std::make_move_iterator(right.displacement.begin()),
                             std::make_move_iterator(right.displacement.end()));
    std::vector<Vector> seed;
    for (const auto column : chart.free_columns()) {
        const auto& u = left.displacement[static_cast<std::size_t>(column)];
        seed.push_back(exact(f, {q(u[0]), q(u[1]), q(u[2])}));
    }
    const auto motion = take(chart.lift({id, seed}, limits, workspace, plan));
    REQUIRE(motion.size() == left.displacement.size());
    for (std::size_t i = 0; i < motion.size(); ++i)
        for (std::size_t axis = 0; axis < 3; ++axis)
            CHECK(q(motion.values()[i][axis]) == q(left.displacement[i][axis]));
    left.reaction.insert(left.reaction.end(), std::make_move_iterator(right.reaction.begin()),
                         std::make_move_iterator(right.reaction.end()));
    const auto dual = take(chart.transpose({id, left.reaction}, limits, workspace, plan));
    for (const auto& triple : dual.independent_force.values())
        for (const auto& v : triple)
            CHECK(v.sign() == 0);
    const auto& constraints = chart.original();
    REQUIRE(dual.original_multipliers.size() == constraints.original_rows().size());
    std::vector<Point> returned(motion.size());
    for (std::size_t i = 0; i < dual.original_multipliers.size(); ++i) {
        for (const auto& entry : take(constraints.row(static_cast<core::Index>(i))))
            for (std::size_t j = 0; j < 3; ++j)
                returned[static_cast<std::size_t>(entry.column)][j] +=
                    q(entry.coefficient) * q(dual.original_multipliers.values()[i][j]);
    }
    Q work{};
    for (std::size_t i = 0; i < motion.size(); ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            CHECK(returned[i][j] == q(left.reaction[i][j]));
            work += returned[i][j] * q(motion.values()[i][j]);
        }
    }
    CHECK(work == 0);
    CHECK(id == take(chart.identity()));
}
} // namespace
