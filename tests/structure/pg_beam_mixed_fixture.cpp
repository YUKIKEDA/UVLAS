#include "pg_beam_axial.hpp"
#include "pg_beam_mixed.hpp"
#include "pg_trace_test_support.hpp"

#include <Eigen/Geometry>
namespace {
using namespace pg_trace_test;
using Vector = PgCartesianExactPosition;
double value(const ExactRational& x) {
    return q(x).convert_to<double>();
}
// Pivoted orthogonalization chooses a better scaled subset. Its size comes
// from the exact chart, never from a numerical rank tolerance.
struct Selection {
    std::vector<core::Index> rows;
    std::vector<double> lengths;
};
Selection independent_rows(const PgSparseChart& chart, pg_mixed::M& trace) {
    const auto& original = chart.original();
    pg_mixed::M all =
        pg_mixed::M::Zero(static_cast<Eigen::Index>(original.original_rows().size()), trace.cols());
    std::vector<double> lengths;
    for (Eigen::Index i = 0; i < all.rows(); ++i) {
        for (const auto& term : take(original.row(i)))
            all(i, term.column) = value(term.coefficient);
        lengths.push_back(all.row(i).norm());
        if (lengths.back() > 0)
            all.row(i) /= lengths.back();
    }
    Selection chosen;
    auto remaining = all;
    for (Eigen::Index i = 0; i < trace.rows(); ++i) {
        Eigen::Index index = 0;
        const double norm = remaining.rowwise().norm().maxCoeff(&index);
        REQUIRE(norm > 1e-6);
        trace.row(i) = all.row(index);
        chosen.rows.push_back(index);
        chosen.lengths.push_back(lengths[static_cast<std::size_t>(index)]);
        const pg_mixed::V direction = remaining.row(index).transpose() / norm;
        const pg_mixed::V projection = remaining * direction;
        remaining -= projection * direction.transpose();
    }
    REQUIRE(remaining.cwiseAbs().maxCoeff() < 1e-10);
    return chosen;
}

std::array<ExactRational, 9> rational_rotation(Fixture& f, const pg_mixed::Rotation& r) {
    const Eigen::Quaterniond quaternion(r);
    const auto w = independent_double(quaternion.w());
    const std::array<Q, 3> v{independent_double(quaternion.x()), independent_double(quaternion.y()),
                             independent_double(quaternion.z())};
    const Q norm = w * w + v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    std::array<ExactRational, 9> result;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            Q entry = 2 * v[i] * v[j];
            if (i == j)
                entry += 2 * w * w - norm;
            else
                entry += ((i + 1) % 3 == j ? -2 : 2) * w * v[3 - i - j];
            entry /= norm;
            result[3 * i + j] = rat(f, numerator(entry), denominator(entry));
            REQUIRE(std::abs(value(result[3 * i + j]) - r(static_cast<Eigen::Index>(i),
                                                          static_cast<Eigen::Index>(j))) < 1e-13);
        }
    return result;
}
void original_rows(Fixture& f, const uvlas::structure::detail::PgBeamAxialInput& x,
                   const Selection& selection, const pg_mixed::Result& result, double scale,
                   const PgReferenceLimits& limits, core::ResourcePlan& plan) {
    const auto& state = result.state;
    const auto rotation = rational_rotation(f, state.rotation);
    const auto binary = [&](double a) {
        return take(ExactRational::from_binary64(a, limits.algebra, plan));
    };
    Vector p{}, zero{};
    for (std::size_t i = 0; i < 3; ++i)
        p[i] = binary(state.p[static_cast<Eigen::Index>(i)]);
    const auto reference = x.patch.reference_coordinates();
    std::vector<Vector> coordinates(reference.size()), zero_direction(reference.size()),
        multipliers(x.attachment.rows().size());
    for (std::size_t i = 0; i < reference.size(); ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            const Q a = q(reference[i][j]) +
                        independent_double(state.displacements(static_cast<Eigen::Index>(i),
                                                               static_cast<Eigen::Index>(j)));
            coordinates[i][j] = rat(f, numerator(a), denominator(a));
        }
    for (std::size_t i = 0; i < selection.rows.size(); ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            const auto component =
                state.multipliers(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
            multipliers[static_cast<std::size_t>(selection.rows[i])][j] =
                binary(component / selection.lengths[i]);
        }
    using namespace uvlas::structure::detail;
    const BeamReferenceFrame tip{rotation, p};
    const auto action = take(
        evaluate_pg_beam_trace(x.attachment,
                               {take(x.attachment.chart().identity()), coordinates, zero_direction,
                                multipliers, x.endpoint, tip, x.endpoint, tip, zero, zero},
                               limits, plan));
    double gap = 0;
    for (const auto& row : action.gap.values())
        for (const auto& y : row)
            gap = std::max(gap, std::abs(value(y)));
    const auto& ref = result.reaction;
    pg_mixed::V error = ref;
    for (std::size_t j = 0; j < 3; ++j) {
        error[static_cast<Eigen::Index>(j)] -= value(action.world_force[j]);
        error[static_cast<Eigen::Index>(j + 3)] -= value(action.local_moment[j]);
        for (std::size_t i = 0; i < reference.size(); ++i)
            error[static_cast<Eigen::Index>(6 + 3 * i + j)] -=
                value(action.shell_force.values()[i][j]);
    }
    const double relative = error.norm() / ref.norm();
    const double original = (result.imbalance - error).norm() / scale;
    double geometric = 0;
    for (Eigen::Index i = 0; i < 3; ++i)
        for (Eigen::Index j = 0; j < 3; ++j)
            geometric = std::max(
                geometric, std::abs(value(action.geometric[static_cast<std::size_t>(3 * i + j)]) -
                                    result.geometric(i, j)));
    CAPTURE(gap, relative, original, geometric);
    // Direct component comparison at the small-system tolerance (numeric-tests.mdc).
    CHECK(geometric < 1e-12);
    CHECK(original < 1e-8);
    CHECK(gap < 1e-9);
    CHECK(relative < 1e-8);
}
} // namespace
TEST_CASE("Mixed shell loads reach the same beam attachment by KKT and elimination",
          "[V-JOINT][V-PG][CN-D02][CN-D03][CN-D04][SH-D05][BM-D01][verification]") {
    using namespace uvlas::structure::detail;
    using V = PgCartesianExactPosition;
    Fixture f;
    const auto one = f.r("1"), zero = f.r("0"), young = f.r("1000"), rigidity = f.r("50"),
               tol = f.r("1", "100000000000000000000");
    for (auto& h : f.heights)
        h = f.r("1", "10");
    std::array<ExactRational, 9> identity;
    for (auto i : {0U, 4U, 8U})
        identity[i] = f.r("1");
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    const V root{}, end{f.r("1"), {}, {}}, origin{f.r("1"), f.r("-1", "2"), {}};
    auto model = patch(f, {identity, origin, one}, workspace, plan);
    auto limits = query_limits();
    limits.maximum_scalar_operations = 300'000'000;
    limits.maximum_partition_visits = 100'000'000;
    const auto basis = take(model.info()).identity;
    const auto face = [&](const Q& s) {
        const auto edges = vertical_edges(f, model, s, Q{1});
        const auto spans = edge_spans(edges, zero, one);
        return take(PgFullTrace::prepare_support(model, spans, basis, model.reference_coordinates(),
                                                 {limits, 30000}, workspace, plan));
    };
    const auto left = face(0), right = face(1);
    constexpr PgConstraintId id{71};
    const std::array patches{PgConstraintPatchBinding{numerics::PatchId{12}, model}};
    const std::array sources{PgConstraintTraceBinding{id, left, 0, {}}};
    auto global = take(PgGlobalConstraints::prepare(patches, sources, {limits, 1, 1, 4096, 30000},
                                                    workspace, plan));
    limits.algebra.maximum_value_bits = 65536;
    limits.algebra.maximum_work_bits = 262144;
    auto chart =
        take(PgSparseChart::prepare(std::move(global), {limits, 140, 140, 12000}, workspace, plan));
    const auto support = take(PgRigidSupportRows::prepare(
        std::move(chart), patches, std::array{id}, {limits, limits, left.original_rows().size()},
        workspace, plan));
    const auto input = [&](const PgFullTrace& load, const V& endpoint, const ExactRational& force) {
        return PgBeamAxialInput{
            model, support, load, {identity, root}, {identity, endpoint}, rigidity, young,
            force, tol,     8};
    };
    const auto x = input(right, end, one);
    const auto axial = take(solve_pg_beam_axial(x, limits, workspace, plan));
    pg_mixed::Model data;
    const auto n = static_cast<Eigen::Index>(model.reference_coordinates().size());
    const auto pivots = support.chart().pivots();
    data.trace = pg_mixed::M::Zero(static_cast<Eigen::Index>(pivots.size()), n);
    data.reference.resize(n, 3);
    data.translation.resize(n);
    data.face.resize(n);
    for (Eigen::Index i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        for (Eigen::Index j = 0; j < 3; ++j)
            data.reference(i, j) =
                value(model.reference_coordinates()[k][static_cast<std::size_t>(j)]);
        data.translation[i] = value(model.translation()[k]);
        data.face[i] = value(axial.external_force.values()[k][0]);
    }
    const auto selection = independent_rows(support.chart(), data.trace);
    data.arms.resize(data.trace.rows(), 3);
    data.weights.resize(data.trace.rows());
    for (std::size_t i = 0; i < selection.rows.size(); ++i) {
        const auto& row = support.rows()[static_cast<std::size_t>(selection.rows[i])];
        const auto k = static_cast<Eigen::Index>(i);
        data.weights[k] = value(row.translation) / selection.lengths[i];
        for (std::size_t j = 0; j < 3; ++j) {
            const Q arm = q(row.reference_position[j]) - q(row.translation) * q(end[j]);
            data.arms(k, static_cast<Eigen::Index>(j)) =
                arm.convert_to<double>() / selection.lengths[i];
        }
    }
    const auto* rank = take(take(model.conditioning().reference_basis())->rank());
    const auto rows = take(rank->rows());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& row = rows[i];
        pg_mixed::V coefficients(n);
        for (Eigen::Index j = 0; j < n; ++j)
            coefficients[j] = value(take(
                model.conditioning().coefficient({j}, static_cast<core::Index>(i), limits, plan)));
        if (coefficients.isZero(0.0))
            continue;
        data.basis.push_back(
            {static_cast<unsigned>(row.powers.first), static_cast<unsigned>(row.powers.second),
             static_cast<unsigned>(row.field),
             static_cast<unsigned>(2 * row.cell.first + row.cell.second), std::move(coefficients)});
    }
    const auto rule = pg_mixed::prepare(data);
    for (const pg_mixed::Triple& load :
         {pg_mixed::Triple{1, 0, 0}, pg_mixed::Triple{1, .004, -.003}}) {
        const auto kkt = pg_mixed::solve(data, rule, load, false);
        const auto reduced = pg_mixed::solve(data, rule, load, true);
        const auto& a = kkt.state;
        const auto& b = reduced.state;
        const double state = std::max({(a.p - b.p).cwiseAbs().maxCoeff(),
                                       (a.rotation - b.rotation).cwiseAbs().maxCoeff(),
                                       (a.displacements - b.displacements).cwiseAbs().maxCoeff()});
        const double dual =
            (kkt.reaction - reduced.reaction).norm() / (load.norm() * data.face.norm());
        CAPTURE(load[1], n, pivots.size(), kkt.residual, reduced.residual, kkt.gap, reduced.gap,
                kkt.updates, reduced.updates, state, dual);
        CHECK(state < 1e-8);
        CHECK(dual < 1e-8);
        CHECK(kkt.residual < 1e-8);
        CHECK(reduced.residual < 1e-8);
        CHECK(kkt.gap < 1e-9);
        CHECK(reduced.gap < 1e-9);
        for (const auto* result : {&kkt, &reduced}) {
            const auto& solved = result->state;
            const pg_mixed::Triple centre =
                (data.reference + solved.displacements).transpose() * data.face;
            const pg_mixed::Triple moment =
                solved.rotation.transpose() * (centre - solved.p).cross(load);
            const double force_error = (result->reaction.head<3>() + load).norm();
            const double moment_error = (result->reaction.segment<3>(3) + moment).norm();
            CAPTURE(force_error, moment_error);
            CHECK(force_error < 1e-8);
            CHECK(moment_error < 1e-8);
            original_rows(f, x, selection, *result, load.norm() * data.face.norm(), limits, plan);
        }
        if (load[1] == 0) {
            const double displacement = data.face.dot(a.displacements.col(0));
            CHECK(std::abs(displacement / value(axial.loaded_face_displacement) - 1) < 1e-8);
        }
    }
}
