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

template <class Input>
PgGlobalConstraintInfo admit_trace_action(const PgRigidSupportRows& support, const Input& x,
                                          ReferenceArithmetic& m, bool rates = false) {
    m.cancel();
    if (partition_take(support.chart().identity()) != x.chart)
        partition_fail(core::FailureCode::StaleGeneration);
    const auto& original = support.chart().original();
    const auto info = partition_take(original.info());
    const auto rows = support.rows();
    const auto n = static_cast<std::size_t>(info.columns);
    if (support.group_count() != 1 || !info.common_cartesian || rows.empty())
        partition_fail(core::FailureCode::Unsupported);
    if (x.coordinates.size() != n || x.direction.size() != n || x.multipliers.size() != rows.size())
        partition_fail(core::FailureCode::InvalidInput);
    for (const auto& source : original.sources()) {
        m.visit(1);
        if (source.kind != PgTraceKind::Support || source.overlaps == 0 ||
            source.world_components != 7)
            partition_fail(core::FailureCode::Unsupported);
    }
    const auto slots =
        partition_add(partition_mul(rates ? 9 : 6, rows.size()), partition_mul(3, n));
    m.admit(partition_add(reference_live_rationals, slots));
    return info;
}
PgRigidTraceAction trace_action(const PgRigidSupportRows& support, const PgRigidTraceInput& x,
                                const PgGlobalConstraintInfo& info, ReferenceArithmetic& m) {
    auto& plan = m.plan;
    const auto& original = support.chart().original();
    const auto rows = support.rows();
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
}

Triple apply_matrix(ReferenceArithmetic& m, const BeamMatrix3& a, const Triple& x,
                    bool transpose = false) {
    Triple y;
    for (std::size_t j = 0; j < 3; ++j)
        for (std::size_t k = 0; k < 3; ++k)
            y[j] = m.add(y[j], m.mul(a[transpose ? 3 * k + j : 3 * j + k], x[k]));
    return y;
}

BeamMatrix3 product(ReferenceArithmetic& m, const BeamMatrix3& a, const BeamMatrix3& b,
                    bool transpose_right = false) {
    BeamMatrix3 y;
    for (std::size_t j = 0; j < 3; ++j)
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t l = 0; l < 3; ++l)
                y[3 * j + k] = m.add(
                    y[3 * j + k], m.mul(a[3 * j + l], b[transpose_right ? 3 * k + l : 3 * l + k]));
    return y;
}

Triple difference(ReferenceArithmetic& m, const Triple& a, const Triple& b) {
    Triple out;
    for (std::size_t j = 0; j < 3; ++j)
        out[j] = m.sub(a[j], b[j]);
    return out;
}

void move_to_endpoint(ReferenceArithmetic& m, const PgBeamTraceInput& x, const Triple& arm,
                      PgRigidTraceAction& out) {
    const auto& b0 = x.reference_endpoint.rotation;
    const auto f = apply_matrix(m, x.endpoint.rotation, out.world_force, true);
    const auto torque = vector_product(m, arm, f);
    auto moment = apply_matrix(m, b0, out.local_moment, true);
    ExactRational dot;
    for (std::size_t j = 0; j < 3; ++j) {
        out.local_moment[j] = m.add(moment[j], torque[j]);
        dot = m.add(dot, m.mul(arm[j], f[j]));
    }
    // B0^T H B0 plus the force contracted with the second derivative
    // of x + B Exp(u) arm in the endpoint's fixed right chart.
    const auto hb = product(m, out.geometric, b0);
    const auto two = m.constant("2");
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            auto value = m.div(m.add(m.mul(arm[i], f[j]), m.mul(arm[j], f[i])), two);
            if (i == j)
                value = m.sub(value, dot);
            for (std::size_t k = 0; k < 3; ++k)
                value = m.add(value, m.mul(b0[3 * k + i], hb[3 * k + j]));
            out.geometric[3 * i + j] = std::move(value);
        }
    out.work = m.info();
}

PgRigidTraceAction beam_action(const PgRigidSupportRows& support, const PgBeamTraceInput& x,
                               const PgGlobalConstraintInfo& info, ReferenceArithmetic& m) {
    const auto one = m.constant("1");
    for (const auto& pose :
         {x.reference_endpoint, x.endpoint, x.reference_attachment, x.attachment})
        validate_frame(m, {pose.rotation, pose.origin_metres, one});
    const auto& b0 = x.reference_endpoint.rotation;
    const auto& b = x.endpoint.rotation;
    const auto r = product(m, b, b0, true);
    const auto offset =
        difference(m, x.reference_attachment.origin_metres, x.reference_endpoint.origin_metres);
    const auto arm = apply_matrix(m, b0, offset, true);
    if (product(m, r, x.reference_attachment.rotation) != x.attachment.rotation ||
        apply_matrix(m, b, arm) !=
            difference(m, x.attachment.origin_metres, x.endpoint.origin_metres))
        partition_fail(core::FailureCode::InvalidInput);
    const auto angle = apply_matrix(m, b0, x.delta_endpoint_right_radians);
    const auto shift =
        difference(m, x.delta_endpoint_metres,
                   apply_matrix(m, b, vector_product(m, arm, x.delta_endpoint_right_radians)));
    auto out = trace_action(support,
                            {x.chart, x.coordinates, x.direction, x.multipliers,
                             x.reference_attachment.origin_metres, x.attachment.origin_metres, r,
                             shift, angle},
                            info, m);
    move_to_endpoint(m, x, arm, out);
    return out;
}

void add_motion(ReferenceArithmetic& m, const PgRigidSupportRows& support,
                const PgBeamTraceMotion& motion, PgBeamTraceRates& out) {
    const auto& original = support.chart().original();
    const auto rows = support.rows();
    const auto power = [&](ExactRational& sum, const Triple& force, const Triple& rate) {
        for (std::size_t k = 0; k < 3; ++k)
            sum = m.add(sum, m.mul(force[k], rate[k]));
    };
    power(out.endpoint_power, out.action.world_force, motion.world_velocity);
    power(out.endpoint_power, out.action.local_moment, motion.body_omega);
    for (std::size_t j = 0; j < motion.velocity.size(); ++j) {
        m.visit(1);
        power(out.shell_power, out.action.shell_force.values()[j], motion.velocity[j]);
    }
    for (std::size_t i = 0; i < rows.size(); ++i) {
        m.visit(1);
        const auto& row = rows[i];
        auto& result = out.acceleration_gap.values()[i];
        Triple radius;
        for (std::size_t k = 0; k < 3; ++k) {
            radius[k] = m.sub(row.reference_position[k],
                              m.mul(row.translation, motion.reference_endpoint.origin_metres[k]));
            result[k] = m.neg(m.mul(row.translation, motion.world_acceleration[k]));
        }
        const auto local = apply_matrix(m, motion.reference_endpoint.rotation, radius, true);
        const auto spin = vector_product(m, motion.body_omega, local);
        auto turning = vector_product(m, motion.body_omega, spin);
        const auto tangential = vector_product(m, motion.body_alpha, local);
        for (std::size_t k = 0; k < 3; ++k)
            turning[k] = m.add(turning[k], tangential[k]);
        result = difference(m, result, apply_matrix(m, motion.endpoint.rotation, turning));
        for (const auto& term : partition_take(original.row(partition_index(i)))) {
            m.visit(1);
            const auto& acceleration = motion.acceleration[static_cast<std::size_t>(term.column)];
            for (std::size_t k = 0; k < 3; ++k)
                result[k] = m.add(result[k], m.mul(term.coefficient, acceleration[k]));
        }
    }
    out.action.work = m.info();
}

} // namespace

core::Result<PgRigidTraceAction> evaluate_pg_rigid_trace(const PgRigidSupportRows& support,
                                                         const PgRigidTraceInput& x,
                                                         const PgReferenceLimits& limits,
                                                         core::ResourcePlan& plan) noexcept {
    return partition_entry([&]() -> core::Result<PgRigidTraceAction> {
        ReferenceArithmetic m{limits, plan};
        const auto info = admit_trace_action(support, x, m);
        return trace_action(support, x, info, m);
    });
}

core::Result<PgRigidTraceAction> evaluate_pg_beam_trace(const PgRigidSupportRows& support,
                                                        const PgBeamTraceInput& x,
                                                        const PgReferenceLimits& limits,
                                                        core::ResourcePlan& plan) noexcept {
    return partition_entry([&]() -> core::Result<PgRigidTraceAction> {
        ReferenceArithmetic m{limits, plan};
        const auto info = admit_trace_action(support, x, m);
        return beam_action(support, x, info, m);
    });
}

core::Result<PgBeamTraceRates> evaluate_pg_beam_motion(const PgRigidSupportRows& support,
                                                       const PgBeamTraceMotion& x,
                                                       const PgReferenceLimits& limits,
                                                       core::ResourcePlan& plan) noexcept {
    return partition_entry([&]() -> core::Result<PgBeamTraceRates> {
        ReferenceArithmetic m{limits, plan};
        const PgBeamTraceInput rate{x.chart,
                                    x.coordinates,
                                    x.velocity,
                                    x.multipliers,
                                    x.reference_endpoint,
                                    x.endpoint,
                                    x.reference_attachment,
                                    x.attachment,
                                    x.world_velocity,
                                    x.body_omega};
        const auto info = admit_trace_action(support, rate, m, true);
        if (x.acceleration.size() != x.coordinates.size())
            partition_fail(core::FailureCode::InvalidInput);
        PgBeamTraceRates out;
        out.action = beam_action(support, rate, info, m);
        out.acceleration_gap =
            partition_take(plan.allocate<Triple>(info.rows, partition_operation));
        add_motion(m, support, x, out);
        return out;
    });
}
} // namespace uvlas::structure::detail
