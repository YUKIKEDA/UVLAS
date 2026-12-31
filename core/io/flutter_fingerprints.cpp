#include "io/flutter_fingerprints.hpp"

#include "io/external_detail.hpp"
#include "io/fingerprint_detail.hpp"
#include "io/flutter_refinement.hpp"
#include "io/transport_policy.hpp"

namespace uvlas::io {
namespace {
using namespace fingerprint_detail;
using schema_detail::field;
// Encode only validated solver records. Object order, decimal spelling,
// source ordinals and descriptive notes must not enter a compatibility key.
struct Policy {
    const PlateFields& plate;
    ExactLimits each;
    void write(Fields& f, NodeView n, unsigned depth = 0, Text omit = {}) const {
        if (depth > 64)
            throw Code::ResourceExceeded;
        f.work.charge();
        const auto& rows = plate.quantities;
        const auto pos =
            std::lower_bound(rows.begin(), rows.end(), n.ordinal(), [&](const auto& q, auto key) {
                f.work.charge();
                return q.field < key;
            });
        if (pos != rows.end() && pos->field == n.ordinal()) {
            f.word(1);
            const auto& q = pos->original;
            const auto pi = q.pi_power();
            f.word(static_cast<U>(pi));
            auto value = q.materialize(each);
            if (pi) {
                auto units = q.units();
                units.angle = Angle::radian;
                const auto length = q.source().size() + q.divisor().size() + 1;
                value = read_detail::read_value(n, units, q.dimension(),
                                                {length, length, length, each.bits})
                            .materialize(each);
            }
            if (!value)
                throw value.error();
            f.scalar(*value);
            return;
        }
        const auto v = n.value();
        if (const auto* text = std::get_if<Text>(&v)) {
            f.word(2);
            f.frame(*text);
        } else if (const auto* flag = std::get_if<bool>(&v)) {
            f.word(3);
            f.word(*flag ? 1 : 0);
        } else if (const auto* count = std::get_if<U>(&v)) {
            f.word(4);
            f.word(*count);
        } else if (const auto* index = std::get_if<std::int64_t>(&v)) {
            require(*index >= 0);
            f.word(4);
            f.word(static_cast<U>(*index));
        } else if (std::holds_alternative<ArrayTag>(v)) {
            f.word(5);
            f.word(n.size());
            for (auto item = n.first(); item; item = item->next())
                write(f, *item, depth + 1);
        } else if (std::holds_alternative<ObjectTag>(v)) {
            f.word(6);
            f.work.reserve<NodeView>(n.size());
            std::vector<NodeView> fields;
            fields.reserve(n.size());
            for (auto item = n.first(); item; item = item->next()) {
                f.work.charge();
                const auto key = *item->key();
                if (!depth && !omit.empty() && key == omit)
                    continue;
                if (key != "reason" && key != "provenance" && key != "description" &&
                    key != "maximum_bytes")
                    fields.push_back(*item);
            }
            std::sort(fields.begin(), fields.end(), [&](NodeView a, NodeView b) {
                f.work.charge();
                return *a.key() < *b.key();
            });
            f.word(fields.size());
            for (auto item : fields) {
                f.frame(*item.key());
                write(f, item, depth + 1);
            }
        } else
            throw Code::Unsupported;
    }
};
// Comparison-only digests cannot be passed to the restart interface.
enum class Purpose { Restart, Refinement, Duration, RequestedRoots, KrylovDimension };
numeric::Result<Fingerprints>
identify(Purpose purpose, const StaticInput& input, const StaticRunLimits& cfg,
         const j1::TransientControls& controls, const std::optional<BranchCorrection>& arc,
         PgTraceLimits limits, RequirementLimits cap, const std::stop_token& stop) noexcept {
    return trace_detail::attempt([&] {
        trace_detail::Work work{limits, stop};
        work.charge();
        const auto& p = input.plate().input().data();
        const auto root = schema_detail::ExternalAccess::root(input.catalog());
        const auto analysis = field(root, "analysis"), numerics = field(root, "numerics");
        if (schema_detail::tag(analysis) != "flutter" || !p.free_transport || !p.window)
            throw Code::Unsupported;
        require(cfg.wake_intervals == p.window->intervals);
        const auto effective = apply_static_policy(input.numerics(), cfg.solver);
        if (!effective)
            throw effective.error();
        const auto& s = *effective;
        const auto& t = s.tangent;
        const auto plate = input.plate().trial();
        const auto& patch = plate.patch;
        const auto& chart = plate.chart.data();
        const auto& eq = plate.chart.equations().data();
        require(eq.blocks.size() == 1 && eq.blocks.front().physical == patch.physical &&
                eq.columns && eq.blocks.front().columns == eq.columns);
        const auto& block = eq.blocks.front();
        if (trace_detail::identity({patch.transform, patch.partition, patch.frame, {}, {}}, work) !=
            block.basis)
            throw Code::StaleGeneration;
        const auto& data = patch.partition.data();
        require(data.mesh.layers.size() == 1);
        const Policy policy{p, cap.each};
        Fingerprints ids;
        ids[0] = group(work, Group::Model, "flutter-fixed-model-v1", [&](Fields& f) {
            for (auto id : {p.shell, p.geometry, p.surface, p.root_boundary})
                f.word(id);
            f.id(data.identity);
            for (const auto& row : patch.frame.rotation)
                for (const auto& x : row)
                    f.scalar(x);
            for (const auto& x : patch.frame.origin)
                f.scalar(x);
            f.scalar(patch.frame.length);
            f.word(p.chordwise);
            f.word(p.spanwise);
            f.rows(input.plate().seed(), chart.id, chart.free_columns.size());
            policy.write(f, field(root, "flow"));
            f.scalar(p.core_radius);
            policy.write(f, field(analysis, "loads"));
        });
        ids[1] = group(work, Group::Basis, "j1-pg-basis-v1", [&](Fields& f) {
            f.word(block.physical);
            f.word(block.offset);
            f.word(block.columns);
            f.id(block.basis);
        });
        ids[2] = group(work, Group::Material, "flutter-isotropic-v1", [&](Fields& f) {
            const auto& layer = data.mesh.layers.front();
            f.word(patch.physical);
            f.word(p.material);
            f.word(layer.id);
            for (const auto* q : {&layer.lower, &layer.upper, &p.density, &p.young, &p.poisson})
                f.scalar(*q);
            f.law(plate.material.young);
            f.law(plate.material.poisson);
            const auto shell = external_detail::at(field(field(root, "model"), "shells"), 0);
            const auto ply = external_detail::at(field(shell, "layers"), 0);
            policy.write(f, field(field(ply, "axis"), "direction"));
        });
        ids[3] = group(work, Group::Constraint, "flutter-affine-chart-v1", [&](Fields& f) {
            f.word(p.support);
            f.id(eq.id);
            f.id(chart.id);
            f.word(chart.free_columns.size());
            for (auto i : chart.free_columns)
                f.word(i);
        });
        const bool refine = purpose == Purpose::Refinement;
        const bool duration = purpose == Purpose::Duration;
        const Text omit = purpose == Purpose::RequestedRoots    ? "nev"
                          : purpose == Purpose::KrylovDimension ? "ncv"
                                                                : "";
        const Text tag = purpose == Purpose::RequestedRoots    ? "flutter-nev-v1"
                         : purpose == Purpose::KrylovDimension ? "flutter-ncv-v1"
                         : duration                            ? "flutter-duration-v1"
                         : refine                              ? "flutter-refinement-v1"
                                                               : "flutter-fixed-algorithm-v2";
        ids[4] = group(work, Group::Algorithm, tag, [&](Fields& f) {
            for (auto name : {"kind", "physics", "intervals", "step", "search", "branches"})
                if (!refine || Text(name) != "step")
                    policy.write(f, field(analysis, name));
            const auto wake = field(analysis, "wake");
            for (auto name : {"model", "mapping", "convection"})
                policy.write(f, field(wake, name));
            const auto retention = field(wake, "retention");
            if (duration) {
                for (auto name : {"kind", "distance", "error_budget"})
                    policy.write(f, field(retention, name));
            } else {
                policy.write(f, retention);
            }
            for (auto name : {"patch", "quadrature", "linear", "newton", "eigen", "wake_rows"})
                policy.write(f, field(numerics, name), 0, Text(name) == "eigen" ? omit : Text{});
            if (purpose == Purpose::Restart || !omit.empty())
                f.word(cfg.wake_intervals);
            f.word(cfg.flutter_rank ? 1 : 0);
            f.word(arc.has_value());
            if (arc)
                f.scalar(arc->tolerance);
            f.word(s.iterations);
            f.word(s.line_trials);
            f.scalar(s.minimum_step);
            f.word(t.value.plate.determinant_splits);
            f.word(s.krylov.restart);
            f.word(s.krylov.actions);
            f.word(controls.linear.restart);
            f.word(controls.linear.actions);
            f.word(controls.iterations);
            f.word(controls.line_trials);
            f.real(controls.force_tolerance);
            f.real(controls.linear_fraction);
            f.word(controls.endpoint.plate.determinant_splits);
            f.word(controls.endpoint.flow.probe_steps);
        });
        ids[5] = group(
            work, Group::Precision, "flutter-retained-v1",
            [&](Fields& f) {
                for (auto name : {"precision", "scales", "error_groups"})
                    policy.write(f, field(numerics, name));
                policy.write(f, field(root, "observations"));
                const auto& c = t.value.conversion;
                for (const auto* q : {&c.metres, &c.speed, &c.tangent, &c.coefficient})
                    f.scalar(*q);
                const auto& a = t.induction;
                require(a.local.precision == aero::detail::P1Precision::TwoWord ||
                        a.local.precision == aero::detail::P1Precision::Binary64);
                f.word(a.local.precision == aero::detail::P1Precision::TwoWord ? 1 : 0);
                const auto& w = t.value.wing;
                for (auto x : {a.local.basis_width, a.local.derivative_width, a.velocity, a.jvp,
                               a.point_dual, a.strength_dual, a.radius_dual, w.matrix_absolute,
                               w.velocity_scale, w.load_width, t.residual_scale, t.output_width,
                               s.force_scale, s.length_scale, s.force_relative,
                               s.correction_relative, s.observation_relative})
                    f.real(x);
                f.precision(controls.endpoint);
                const auto& axis = controls.endpoint.flow.growth.transport;
                f.word(axis ? 1 : 0);
                // Trapezoidal position bounds are rounded down after multiplying by h.
                // Rebuild both from the SI policy, compare the common velocity bound.
                if (refine) {
                    const auto expected = material_transport(input.numerics(), p.window->step);
                    if (!expected)
                        throw expected.error();
                    if (!axis || axis->trapezoid != expected->trapezoid ||
                        axis->bdf2 != expected->bdf2)
                        throw Code::StaleGeneration;
                    for (auto x : axis->bdf2)
                        f.real(x);
                } else if (axis)
                    for (const auto* values : {&axis->trapezoid, &axis->bdf2})
                        for (auto x : *values)
                            f.real(x);
            },
            nullptr, &input, cap);
        ids[6] = group(work, Group::Version, "flutter-fixed-version-v1", [](Fields& f) {
            for (auto key :
                 {container_schema.value, Text("flutter_anchor_v1_"), Text("flutter_queue_v1"),
                  Text("flutter_regular_v1_"), Text("flutter_point_v1_"), Text("flutter_scan_v1_"),
                  Text("resume-budget-v1"), Text("execution_binding_v1"),
                  Text("execution_environment_v1")})
                f.frame(key);
        });
        return ids;
    });
}
} // namespace
numeric::Result<Fingerprints> flutter_fingerprints(const StaticInput& input,
                                                   const StaticRunLimits& cfg,
                                                   const j1::TransientControls& controls,
                                                   const std::optional<BranchCorrection>& arc,
                                                   PgTraceLimits limits, RequirementLimits cap,
                                                   const std::stop_token& stop) noexcept {
    return identify(Purpose::Restart, input, cfg, controls, arc, limits, cap, stop);
}
numeric::Result<void> flutter_detail::same_refinement_problem(RefinementPoint a, RefinementPoint b,
                                                              PgTraceLimits limits,
                                                              RequirementLimits cap,
                                                              const std::stop_token& stop,
                                                              RefinementAxis axis) noexcept {
    const auto id = [&](const RefinementPoint& p) {
        const auto purpose = axis == RefinementAxis::RequestedRoots    ? Purpose::RequestedRoots
                             : axis == RefinementAxis::KrylovDimension ? Purpose::KrylovDimension
                             : axis == RefinementAxis::Duration        ? Purpose::Duration
                                                                       : Purpose::Refinement;
        return identify(purpose, p.input, p.cfg, p.controls, std::nullopt, limits, cap, stop);
    };
    const auto left = id(a);
    if (!left)
        return std::unexpected(left.error());
    const auto right = id(b);
    if (!right)
        return std::unexpected(right.error());
    if (*left != *right)
        return std::unexpected(numeric::Failure(Code::StaleGeneration, "flutter.refinement"));
    return {};
}
} // namespace uvlas::io
