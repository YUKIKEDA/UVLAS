#pragma once
#include "pg_beam_axial.hpp"
#include "pg_beam_mixed.hpp"
#include "pg_trace_test_support.hpp"

namespace pg_mixed_input {
using namespace pg_trace_test;
using Vector = PgCartesianExactPosition;
inline double value(const ExactRational& x) {
    return q(x).convert_to<double>();
}
// Pivoted orthogonalization chooses a better scaled subset. Its size comes
// from the exact chart, never from a numerical rank tolerance.
struct Selection {
    std::vector<core::Index> rows;
    std::vector<double> lengths;
};
inline Selection independent_rows(const PgSparseChart& chart, pg_mixed::M& trace) {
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

template <class Check>
void with_model(const Check& check) {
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
    check(f, x, axial, data, selection, limits, plan);
}
} // namespace pg_mixed_input
