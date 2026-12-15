#include "pg_beam_axial.hpp"

#include "pg_reference_polynomials.hpp"

namespace uvlas::structure::detail {
namespace {
using V = PgCartesianExactPosition;

void require_axial(bool ok) {
    if (!ok)
        partition_fail(core::FailureCode::Unsupported);
}

void check_face(ReferenceArithmetic& m, const PgIntegrationPartition& part,
                std::span<const PgTraceOverlap> ranges, const R& s) {
    const auto edges = partition_take(part.edges());
    const auto vertices = partition_take(part.vertices());
    const auto one = m.constant("1");
    R next;
    for (const auto& r : ranges) {
        m.visit(1);
        const auto& edge = edges[static_cast<std::size_t>(r.left_edge)];
        const auto& a = vertices[static_cast<std::size_t>(edge.vertices[0])];
        const auto& b = vertices[static_cast<std::size_t>(edge.vertices[1])];
        require_axial(edge.external && !r.left_layer && m.compare(a.s, s) == 0 &&
                      m.compare(b.s, s) == 0 && m.compare(r.first, next) == 0 &&
                      ((m.compare(a.t, r.first) == 0 && m.compare(b.t, r.last) == 0) ||
                       (m.compare(b.t, r.first) == 0 && m.compare(a.t, r.last) == 0)));
        next = m.copy(r.last);
    }
    require_axial(m.compare(next, one) == 0);
}

struct Dimensions {
    R beam_length, shell_length, width, thickness;
};

Dimensions qualify(ReferenceArithmetic& m, const PgBeamAxialInput& x) {
    const auto& original = x.attachment.chart().original();
    const auto info = partition_take(x.loaded_face.info());
    const auto id = partition_take(x.patch.info()).identity;
    require_axial(original.layout().size() == 1 && original.sources().size() == 1 &&
                  original.sources().front().kind == PgTraceKind::Support &&
                  info.kind == PgTraceKind::Support);
    if (original.layout().front().basis != id || info.left != id)
        partition_fail(core::FailureCode::StaleGeneration);
    const auto* basis = partition_take(x.patch.conditioning().reference_basis());
    const auto source = partition_take(basis->source());
    const auto graph = partition_take(source.graph.view());
    const auto frame = partition_take(basis->frame());
    const auto thickness = partition_take(source.partition.thickness()).values;
    require_axial(graph.height.terms().empty() && graph.skew.sign() == 0 && !thickness.empty());
    const auto one = m.constant("1");
    const R zero;
    for (std::size_t i = 0; i < 9; ++i) {
        const auto& target = i % 4 == 0 ? one : zero;
        require_axial(m.compare(x.root.rotation[i], target) == 0 &&
                      m.compare(x.endpoint.rotation[i], target) == 0 &&
                      m.compare(frame.rotation[i], target) == 0);
    }
    const auto& end = x.endpoint.origin_metres;
    const auto& root = x.root.origin_metres;
    const auto& origin = frame.origin_metres;
    const auto& width = frame.length_metres;
    require_axial(m.compare(root[0], end[0]) < 0 && m.compare(root[1], end[1]) == 0 &&
                  m.compare(root[2], end[2]) == 0 &&
                  m.compare(end[0], m.add(origin[0], m.mul(width, graph.x0))) == 0 &&
                  m.compare(end[1], m.add(origin[1], m.div(width, m.constant("2")))) == 0 &&
                  m.compare(end[2], origin[2]) == 0);
    for (const auto& h : thickness) {
        m.visit(1);
        require_axial(m.compare(h, thickness.front()) == 0);
    }
    const auto vertices = partition_take(source.partition.vertices());
    for (const auto& edge : partition_take(source.partition.edges())) {
        m.visit(1);
        if (!edge.external)
            continue;
        const auto& a = vertices[static_cast<std::size_t>(edge.vertices[0])];
        const auto& b = vertices[static_cast<std::size_t>(edge.vertices[1])];
        const auto boundary = [&](const R& u, const R& v) {
            return m.compare(u, v) == 0 && (u.sign() == 0 || m.compare(u, one) == 0);
        };
        require_axial(boundary(a.s, b.s) || boundary(a.t, b.t));
    }
    check_face(m, source.partition, original.overlaps(), zero);
    check_face(m, source.partition, x.loaded_face.overlaps(), one);
    return {m.sub(end[0], root[0]), m.mul(width, graph.width), m.copy(width),
            m.copy(thickness.front())};
}

void equilibrate(ReferenceArithmetic& m, const PgBeamAxialInput& x, const Dimensions& d,
                 PgBeamAxialSolution& y) {
    const auto kb = m.div(x.beam_rigidity_newtons, d.beam_length);
    const auto half =
        m.div(m.mul(x.shell_young_pascal, m.mul(d.width, d.thickness)), m.constant("2"));
    const auto one = m.constant("1"), three = m.constant("3");
    auto& u = y.beam_extension;
    auto& v = y.shell_entry_displacement;
    auto& w = y.loaded_face_displacement;
    auto& mu = y.joint_tension;
    auto& p = y.shell_resultant;
    for (;;) {
        m.visit(1);
        const auto stretch = m.add(one, m.div(m.sub(w, v), d.shell_length));
        const auto square = m.square(stretch);
        p = m.mul(half, m.mul(stretch, m.sub(square, one)));
        const auto beam = m.mul(kb, u);
        const auto r0 = m.sub(beam, mu), r1 = m.sub(mu, p), r2 = m.sub(p, x.tension_newtons),
                   gap = m.sub(v, u);
        const auto ok = [&](const R& r) {
            return m.compare(m.abs(r), x.force_tolerance_newtons) <= 0;
        };
        if (ok(r0) && ok(r1) && ok(r2) && gap.sign() == 0) {
            y.root_reaction = m.neg(beam);
            return;
        }
        if (y.updates == x.maximum_updates)
            partition_fail(core::FailureCode::NonlinearUnconverged);
        // Eliminate the four Newton rows from loaded face to clamp.
        const auto tangent = m.div(m.mul(half, m.sub(m.mul(three, square), one)), d.shell_length);
        const auto dm = m.neg(m.add(r1, r2));
        const auto du = m.div(m.sub(dm, r0), kb);
        const auto dv = m.sub(du, gap);
        const auto dw = m.sub(dv, m.div(r2, tangent));
        mu = m.add(mu, dm);
        u = m.add(u, du);
        v = m.add(v, dv);
        w = m.add(w, dw);
        ++y.updates;
    }
}

R uniform_dual(ReferenceArithmetic& m, const R& load, const R& second, const PgTraceOverlap& range,
               PgCoefficientField field, std::uint32_t power) {
    if (field == PgCoefficientField::P)
        return {};
    const auto integral =
        m.div(m.sub(range.last, range.first), index_value(m, static_cast<core::Index>(power) + 1));
    return m.mul(integral, field == PgCoefficientField::C ? m.mul(load, second) : m.copy(load));
}

void recover(ReferenceArithmetic& m, const PgBeamAxialInput& x, const Dimensions& d,
             PgBeamAxialSolution& y, core::Workspace& workspace, const PgReferenceLimits& nested) {
    const auto& original = x.attachment.chart().original();
    const auto reference = x.patch.reference_coordinates();
    const auto allocate = [&](std::size_t n) {
        return partition_take(m.plan.allocate<V>(partition_index(n), partition_operation));
    };
    y.coordinates = allocate(reference.size());
    auto zero = allocate(reference.size());
    const auto& end = x.endpoint.origin_metres;
    const auto strain =
        m.div(m.sub(y.loaded_face_displacement, y.shell_entry_displacement), d.shell_length);
    for (std::size_t i = 0; i < reference.size(); ++i) {
        m.visit(1);
        const auto& b = x.patch.translation()[i];
        const auto& a = reference[i];
        const auto dx = m.add(m.mul(b, y.shell_entry_displacement),
                              m.mul(strain, m.sub(a[0], m.mul(b, end[0]))));
        y.coordinates.values()[i] = {m.add(a[0], dx), m.copy(a[1]), m.copy(a[2])};
    }
    const auto second = m.div(m.square(d.thickness), m.constant("12"));
    y.multipliers = allocate(original.original_rows().size());
    for (std::size_t i = 0; i < y.multipliers.size(); ++i) {
        m.visit(1);
        const auto& row = original.original_rows()[i];
        const auto& range = original.overlaps()[static_cast<std::size_t>(row.source_overlap)];
        y.multipliers.values()[i][0] =
            uniform_dual(m, y.joint_tension, second, range, row.field, row.power);
    }
    auto load = allocate(x.loaded_face.original_rows().size());
    for (std::size_t i = 0; i < load.size(); ++i) {
        m.visit(1);
        const auto& row = x.loaded_face.original_rows()[i];
        const auto& range = x.loaded_face.overlaps()[static_cast<std::size_t>(row.overlap)];
        load.values()[i][0] =
            uniform_dual(m, x.tension_newtons, second, range, row.field, row.power);
    }
    y.external_force =
        partition_take(x.loaded_face.transpose(load.values(), nested, workspace, m.plan));
    const V current{m.add(end[0], y.beam_extension), m.copy(end[1]), m.copy(end[2])}, none{};
    const BeamReferenceFrame tip{x.endpoint.rotation, current};
    y.attachment = partition_take(evaluate_pg_beam_trace(
        x.attachment,
        {y.chart, y.coordinates.values(), zero.values(), y.multipliers.values(), x.endpoint, tip,
         x.endpoint, tip, none, none},
        nested, m.plan));
    for (const auto& gap : y.attachment.gap.values()) {
        m.visit(1);
        for (const auto& value : gap)
            require_axial(value.sign() == 0);
    }
    const auto& force = y.attachment.world_force;
    require_axial(m.add(force[0], y.joint_tension).sign() == 0 && force[1].sign() == 0 &&
                  force[2].sign() == 0);
    for (const auto& moment : y.attachment.local_moment)
        require_axial(moment.sign() == 0);
}
} // namespace
core::Result<PgBeamAxialSolution> solve_pg_beam_axial(const PgBeamAxialInput& x,
                                                      const PgReferenceLimits& limits,
                                                      core::Workspace& workspace,
                                                      core::ResourcePlan& plan) noexcept {
    return partition_entry([&]() -> core::Result<PgBeamAxialSolution> {
        ReferenceArithmetic m{limits, plan};
        m.cancel();
        if (x.beam_rigidity_newtons.sign() <= 0 || x.shell_young_pascal.sign() <= 0 ||
            x.tension_newtons.sign() <= 0 || x.force_tolerance_newtons.sign() <= 0)
            partition_fail(core::FailureCode::InvalidInput);
        const auto slots = partition_add(
            reference_live_rationals,
            partition_add(partition_mul(12, x.patch.reference_coordinates().size()),
                          partition_add(partition_mul(9, x.attachment.rows().size()),
                                        partition_mul(3, x.loaded_face.original_rows().size()))));
        m.admit(slots);
        if (m.compare(x.force_tolerance_newtons, x.tension_newtons) >= 0)
            partition_fail(core::FailureCode::InvalidInput);
        auto nested = limits;
        m.reserve_nested_rationals(nested.algebra, slots);
        const auto dimensions = qualify(m, x);
        PgBeamAxialSolution y;
        y.chart = partition_take(x.attachment.chart().identity());
        equilibrate(m, x, dimensions, y);
        recover(m, x, dimensions, y, workspace, nested);
        return y;
    });
}
} // namespace uvlas::structure::detail
