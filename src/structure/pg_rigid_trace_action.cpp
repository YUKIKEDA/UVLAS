#include "pg_rigid_trace_action.hpp"

#include "pg_reference_polynomials.hpp"

namespace uvlas::structure::detail {
namespace {
using Triple = PgCartesianExactPosition;

Triple vector_product(ReferenceArithmetic& m, const Triple& a, const Triple& b) {
    Triple out;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        out[i] = m.sub(m.mul(a[j], b[k]), m.mul(a[k], b[j]));
    }
    return out;
}

void add_frame_row(ReferenceArithmetic& m, const PgRigidTraceInput& x, const PgRigidSupportRow& row,
                   std::size_t i, const ExactRational& two, PgRigidTraceAction& out) {
    auto& gap = out.gap.values()[i];
    auto& delta = out.differential.values()[i];
    const auto& lambda = x.multipliers[i];
    const auto& b = row.translation;
    Triple arm, local;
    for (std::size_t j = 0; j < 3; ++j) {
        arm[j] = m.sub(row.reference_position[j], m.mul(b, x.reference_origin[j]));
        gap[j] = m.sub(gap[j], m.mul(b, x.origin[j]));
        delta[j] = m.sub(delta[j], m.mul(b, x.delta_origin[j]));
        out.world_force[j] = m.sub(out.world_force[j], m.mul(b, lambda[j]));
    }
    const auto turn = vector_product(m, arm, x.delta_angle);
    for (std::size_t j = 0; j < 3; ++j)
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& r = x.rotation[3 * j + k];
            gap[j] = m.sub(gap[j], m.mul(r, arm[k]));
            delta[j] = m.add(delta[j], m.mul(r, turn[k]));
            local[k] = m.add(local[k], m.mul(r, lambda[j]));
        }
    const auto torque = vector_product(m, local, arm);
    // -lambda^T R [u]^2 arm = (local . arm) |u|^2 - (local . u)(arm . u).
    ExactRational dot;
    for (std::size_t j = 0; j < 3; ++j) {
        out.local_moment[j] = m.add(out.local_moment[j], torque[j]);
        dot = m.add(dot, m.mul(local[j], arm[j]));
    }
    for (std::size_t j = 0; j < 3; ++j)
        for (std::size_t k = 0; k < 3; ++k) {
            auto& value = out.geometric[3 * j + k];
            if (j == k)
                value = m.add(value, dot);
            value =
                m.sub(value, m.div(m.add(m.mul(local[j], arm[k]), m.mul(local[k], arm[j])), two));
        }
}
} // namespace

core::Result<PgRigidTraceAction> evaluate_pg_rigid_trace(const PgRigidSupportRows& support,
                                                         const PgRigidTraceInput& x,
                                                         const PgReferenceLimits& limits,
                                                         core::ResourcePlan& plan) noexcept {
    return partition_entry([&]() -> core::Result<PgRigidTraceAction> {
        ReferenceArithmetic m{limits, plan};
        m.cancel();
        if (partition_take(support.chart().identity()) != x.chart)
            partition_fail(core::FailureCode::StaleGeneration);
        const auto& original = support.chart().original();
        const auto info = partition_take(original.info());
        const auto rows = support.rows();
        const auto n = static_cast<std::size_t>(info.columns);
        if (support.group_count() != 1 || !info.common_cartesian || rows.empty())
            partition_fail(core::FailureCode::Unsupported);
        if (x.coordinates.size() != n || x.direction.size() != n ||
            x.multipliers.size() != rows.size())
            partition_fail(core::FailureCode::InvalidInput);
        for (const auto& source : original.sources()) {
            m.visit(1);
            if (source.kind != PgTraceKind::Support || source.overlaps == 0 ||
                source.world_components != 7)
                partition_fail(core::FailureCode::Unsupported);
        }
        const auto slots = partition_add(partition_mul(6, rows.size()), partition_mul(3, n));
        m.admit(partition_add(reference_live_rationals, slots));
        validate_frame(m, {x.rotation, x.origin, m.constant("1")});
        const auto two = m.constant("2");
        PgRigidTraceAction out;
        out.gap = partition_take(plan.allocate<Triple>(info.rows, partition_operation));
        out.differential = partition_take(plan.allocate<Triple>(info.rows, partition_operation));
        out.shell_force = partition_take(plan.allocate<Triple>(info.columns, partition_operation));
        for (std::size_t i = 0; i < rows.size(); ++i) {
            m.visit(1);
            if (!rows[i].group)
                partition_fail(core::FailureCode::Unsupported);
            for (const auto& term : partition_take(original.row(partition_index(i)))) {
                m.visit(1);
                const auto j = static_cast<std::size_t>(term.column);
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto accumulate = [&](ExactRational& y, const ExactRational& v) {
                        y = m.add(y, m.mul(term.coefficient, v));
                    };
                    accumulate(out.gap.values()[i][k], x.coordinates[j][k]);
                    accumulate(out.differential.values()[i][k], x.direction[j][k]);
                    accumulate(out.shell_force.values()[j][k], x.multipliers[i][k]);
                }
            }
            add_frame_row(m, x, rows[i], i, two, out);
        }
        out.work = m.info();
        return out;
    });
}
} // namespace uvlas::structure::detail
