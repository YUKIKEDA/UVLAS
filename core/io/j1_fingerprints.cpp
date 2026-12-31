#include "io/j1_fingerprints.hpp"

#include "coupled/material_history.hpp"
#include "io/fingerprint_detail.hpp"

namespace uvlas::io {
using namespace fingerprint_detail;
numeric::Result<Fingerprints> j1_fingerprints(const J1RunView& run, PgTraceLimits limits,
                                              const std::stop_token& stop) noexcept {
    return trace_detail::attempt([&] {
        trace_detail::Work work{limits, stop};
        work.charge();
        const auto& m = run.model;
        const auto& plate = m.plate.trial;
        const auto& patch = plate.patch;
        const auto& chart = plate.chart.data();
        const auto& eq = plate.chart.equations().data();
        const auto& grid = m.grid;
        const auto& growth = m.growth;
        const auto& initial = run.replay.initial;
        const auto& recover = run.replay.recovery;
        const auto& solve = run.advance.solve;
        require(!run.forcing.empty() && grid.chordwise && grid.spanwise &&
                grid.key.model == growth.id.value && grid.key.patch == patch.physical);
        require(eq.blocks.size() == 1 && eq.blocks.front().physical == patch.physical &&
                eq.columns && eq.blocks.front().columns == eq.columns);
        const auto& block = eq.blocks.front();
        if (trace_detail::identity({patch.transform, patch.partition, patch.frame, {}, {}}, work) !=
            block.basis)
            throw Code::StaleGeneration;
        const auto& data = patch.partition.data();
        require(data.mesh.layers.size() == 1);
        Fingerprints ids;
        ids[0] = group(work, Group::Model, "j1-fixed-model-v1", [&](Fields& f) {
            if (run.replay.material) {
                const auto key = j1::material_identity(*run.replay.material, limits, stop);
                if (!key)
                    throw key.error();
                f.id(*key);
            }
            f.word(patch.physical);
            f.id(data.identity);
            for (const auto& row : patch.frame.rotation)
                for (const auto& x : row)
                    f.scalar(x);
            for (const auto& x : patch.frame.origin)
                f.scalar(x);
            f.scalar(patch.frame.length);
            f.word(grid.chordwise);
            f.word(grid.spanwise);
            f.real(m.air_density);
            f.pair(growth.radius);
            const auto& x = run.start;
            f.rows(x.structure.position, chart.id, chart.free_columns.size());
            f.rows(x.structure.velocity, chart.id, chart.free_columns.size());
            f.rows(x.structure.load, chart.id, eq.columns);
            f.point(x.wind);
            f.point(x.wind_rate);
            f.word(run.forcing.size());
            for (const auto& e : run.forcing) {
                f.rows(e.external, chart.id, eq.columns);
                f.point(e.wind);
                f.point(e.origin);
            }
        });
        ids[1] = group(work, Group::Basis, "j1-pg-basis-v1", [&](Fields& f) {
            f.word(block.physical);
            f.word(block.offset);
            f.word(block.columns);
            f.id(block.basis);
        });
        ids[2] = group(work, Group::Material, "j1-isotropic-v1", [&](Fields& f) {
            const auto& layer = data.mesh.layers.front();
            f.word(patch.physical);
            f.word(layer.id);
            f.scalar(layer.lower);
            f.scalar(layer.upper);
            f.scalar(m.plate.density);
            f.law(plate.material.young);
            f.law(plate.material.poisson);
        });
        ids[3] = group(work, Group::Constraint, "j1-affine-chart-v1", [&](Fields& f) {
            f.id(eq.id);
            f.id(chart.id);
            f.word(chart.free_columns.size());
            for (auto i : chart.free_columns)
                f.word(i);
        });
        ids[4] = group(work, Group::Algorithm, "j1-bdf2-v1", [&](Fields& f) {
            require(growth.transport == aero::detail::Transport::Prescribed ||
                    growth.transport == aero::detail::Transport::Free);
            f.scalar(m.plate.step);
            f.pair(growth.step);
            f.word(growth.transport == aero::detail::Transport::Free ? 1 : 0);
            for (const auto* t : {&initial.transient, &solve.endpoint, &recover.transient}) {
                f.word(t->plate.determinant_splits);
                f.word(t->flow.probe_steps);
            }
            f.word(solve.linear.restart);
            f.word(solve.linear.actions);
            f.word(solve.iterations);
            f.word(solve.line_trials);
            f.real(solve.force_tolerance);
            f.real(solve.linear_fraction);
            f.scalar(run.advance.acceleration_gap);
            f.scalar(recover.kinematic);
            f.scalar(recover.force);
            f.scalar(recover.acceleration_gap);
        });
        const bool by_axis = initial.transient.flow.growth.transport ||
                             solve.endpoint.flow.growth.transport ||
                             recover.transient.flow.growth.transport;
        ids[5] = group(
            work, Group::Precision, by_axis ? "j1-retained-v2" : "j1-retained-v1",
            [&](Fields& f) {
                const auto& s = initial.scales;
                for (auto x : {s.force, s.flow_rate, s.acceleration, s.flow, s.length, s.velocity})
                    f.real(x);
                f.precision(initial.transient);
                f.precision(solve.endpoint);
                f.precision(recover.transient);
                if (by_axis)
                    for (const auto* t :
                         {&initial.transient, &solve.endpoint, &recover.transient}) {
                        const auto& allowance = t->flow.growth.transport;
                        f.word(allowance ? 1 : 0);
                        if (allowance)
                            for (const auto* axis : {&allowance->trapezoid, &allowance->bdf2})
                                for (double x : *axis) {
                                    require(x >= 0);
                                    f.real(x);
                                }
                    }
            },
            run.requirements);
        ids[6] = group(work, Group::Version, "j1-endpoint-v4", [&](Fields& f) {
            f.frame(container_schema.value);
            f.frame("PG-BDF2/1");
            f.frame(run.replay.material ? "UVWAKE1/2" : "UVWAKE1/1");
            f.frame(run.replay.material ? "J1-MATL/1" : "J1-INIT/1");
            if (recover.transient.flow.growth.transport)
                f.frame(run.replay.material ? "J1-ENDP/4" : "J1-ENDP/3");
            else
                f.frame(run.replay.material ? "J1-ENDP/2" : "J1-ENDP/1");
            f.frame("j1-output/1");
            f.frame("j1-stencil/1");
            f.frame("resume-budget-v1");
            f.frame("execution_binding_v1");
            f.frame("execution_environment_v1");
        });
        return ids;
    });
}
numeric::Result<std::string> encode_j1_manifest(const J1RunView& run,
                                                std::span<const CheckpointChunk> chunks,
                                                J1ManifestLimits limits,
                                                const std::stop_token& stop) noexcept {
    const auto ids = j1_fingerprints(run, limits.fields, stop);
    if (!ids)
        return std::unexpected(ids.error());
    return encode_manifest(*ids, chunks, limits.manifest, stop);
}
numeric::Result<std::vector<ChunkSpec>> decode_j1_manifest(const J1RunView& run,
                                                           std::span<const std::byte> bytes,
                                                           const SourceDigest& declared,
                                                           J1ManifestLimits limits,
                                                           const std::stop_token& stop) noexcept {
    auto valid = check_declaration(bytes, declared, limits.manifest, stop);
    if (!valid)
        return std::unexpected(valid.error());
    const auto ids = j1_fingerprints(run, limits.fields, stop);
    if (!ids)
        return std::unexpected(ids.error());
    return decode_manifest(*ids, bytes, limits.manifest, stop);
}
} // namespace uvlas::io
