#include "coupled/endpoint_history.hpp"

#include "coupled/material_history.hpp"
#include "coupled/pg_grid.hpp"
#include "structure/pg_history_detail.hpp"

#include <bit>
#include <cmath>
namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace shell;
using namespace history_detail;
namespace flow = aero::detail;
Size tag(const EndpointPolicy& p) {
    if (p.recovery.transient.flow.growth.transport)
        return p.material ? 0x554a31454e445004ULL : 0x554a31454e445003ULL;
    return p.material ? 0x554a31454e445002ULL : 0x554a31454e445001ULL;
}
constexpr Size trailer = PgTraceId{}.size();
template <class T>
T take(numeric::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
struct Record : Writer {
    EndpointLayout* layout{};
    Size extent{};
    void real(double x) {
        require(std::isfinite(x), Code::Nonfinite);
        word(std::bit_cast<Size>(x));
    }
    void pair(numeric::WordPair v) {
        if (layout)
            layout->pairs.push_back(extent - remaining);
        real(v.hi);
        real(v.lo);
    }
    void enclosure(const flow::P1Enclosure& x) {
        pair(x.center);
        require(x.radius >= 0, Code::PrecisionUnresolved);
        real(x.radius);
        word(static_cast<Size>(x.exponent));
    }
    void triple(const flow::EnclosedVector& x) {
        for (const auto& v : x)
            enclosure(v);
    }
    void point(const aero::Position& x) {
        for (auto v : x)
            pair(v);
    }
    void block(Bytes bytes) {
        word(bytes.size());
        raw(bytes);
    }
    void stencil(const ParentHistory& p) {
        block(p.plate);
        block(p.wake);
        raw(p.digest);
    }
    void widths(const transfer::Widths& x) {
        scalar(x.metres);
        scalar(x.speed);
        scalar(x.tangent);
        scalar(x.coefficient);
    }
    void policy(const EndpointPolicy& selected) {
        if (selected.material)
            raw(take(material_identity(*selected.material, work.cap, work.stop)));
        const auto& limits = selected.recovery;
        // Numerical policy, independent of available resources on the new host.
        const auto& t = limits.transient;
        const auto& g = t.flow.growth;
        const auto& scatter = g.scatter;
        word(t.projection ? 256 : 0);
        widths(t.mapping.conversion);
        word(static_cast<Size>(scatter.local.precision));
        for (auto x : {scatter.local.basis_width, scatter.local.derivative_width, scatter.velocity,
                       scatter.jvp, scatter.point_dual, scatter.strength_dual, scatter.radius_dual,
                       g.velocity_width, g.birth_width, g.history_width, g.birth_tolerance,
                       g.history_tolerance, t.flow.matrix_absolute, t.flow.velocity_scale,
                       t.flow.output_width, t.tangent_residual_scale})
            real(x);
        scalar(t.value.original);
        scalar(t.value.reduced);
        scalar(t.derivative.original);
        scalar(t.derivative.reduced);
        scalar(limits.kinematic);
        scalar(limits.force);
        scalar(limits.acceleration_gap);
        if (g.transport)
            for (const auto* axis : {&g.transport->trapezoid, &g.transport->bdf2})
                for (double x : *axis)
                    real(x);
    }
    void forcing(EndpointForcing x) {
        point(x.wind);
        point(x.origin);
        word(x.external.values.size());
        for (const auto& row : x.external.values)
            for (const auto& v : row)
                scalar(v);
    }
    void output(const TransientAction& a, const RecoveredEndpoint& out) {
        // Quality state 1: recovered from the discrete endpoint with all
        // component gates checked. No time/refinement certification is implied.
        word(1);
        scalar(out.internal_width);
        for (const auto* v :
             {&out.total_force, &out.force_width, &out.a_bal, &out.dh_v, &out.difference,
              &out.lambda_bal, &out.support, &a.structure.value.kinematic,
              &a.structure.value.balance.original, &a.structure.value.balance.dual.free_force,
              &a.structure.value.balance.dual.lambda, &a.structure.value.balance.support,
              &a.reduced_width, &a.aerodynamic.value.force, &a.aerodynamic.value.width}) {
            word(v->size());
            values(*v);
        }
        widths(a.mapping_error);
        const auto& f = a.flow.value;
        word(out.rows.size());
        for (const auto& row : out.rows) {
            const auto& e = row.equation;
            word(e.station.face.value);
            point(e.station.location);
            point(e.station.chord_tangent);
            point(e.station.span_tangent);
            point(e.station.surface_velocity);
            real(e.circulation);
            enclosure(e.residual);
            enclosure(row.rate);
        }
        word(f.edges.size());
        for (const auto& e : f.edges) {
            word(e.load.edge.value);
            word(e.load.first.value);
            word(e.load.last.value);
            triple(e.location);
            triple(e.load.induced);
            triple(e.load.force);
        }
        word(f.triangles.size());
        for (const auto& t : f.triangles) {
            word(t.face.value);
            word(t.facet.value);
            triple(t.location);
            triple(t.area);
            triple(t.force);
        }
        word(f.vertices.size());
        for (const auto& v : f.vertices) {
            word(v.point.value);
            triple(v.force);
        }
        word(f.generalized.size());
        for (const auto& g : f.generalized) {
            word(g.coordinate.value);
            enclosure(g.force);
        }
        triple(f.force);
        triple(f.moment);
        enclosure(f.power);
        enclosure(f.explicit_power);
    }
};
template <class F>
PlateBytes encode(Work& work, Size cap, const F& write) {
    Record count{{work, cap, nullptr}};
    write(count);
    const auto size = cap - count.remaining;
    storage<unsigned char>(work, size);
    PlateBytes bytes;
    require(size <= bytes.max_size(), limit);
    bytes.reserve(static_cast<std::size_t>(size));
    Record writer{{work, size, &bytes}};
    write(writer);
    require(writer.remaining == 0);
    return bytes;
}
template <class F>
void verify(Reader& reader, Code error, const F& write) {
    const auto expected = encode(reader.work, reader.bytes.size(), write);
    require(std::ranges::equal(reader.raw(expected.size()), expected), error);
}
ParentHistory read_stencil(Reader& in, const ParentHistoryLimits& limits) {
    ParentHistory record;
    auto block = [&](Size max) {
        const auto n = in.word();
        require(n <= max, limit);
        const auto data = in.raw(n);
        storage<unsigned char>(in.work, n);
        return PlateBytes(data.begin(), data.end());
    };
    record.plate = block(limits.plate.payload_bytes);
    record.wake = block(limits.wake_bytes);
    std::ranges::copy(in.raw(record.digest.size()), record.digest.begin());
    return record;
}
struct EndpointState {
    PgValues v, zero, full;
    std::vector<flow::MaterialPosition> points, delta;
    EndpointState(const TransientModel& m, const TransientParent& next, Work& work) {
        const auto& cols = m.plate.trial.chart.data().free_columns;
        const auto& current = next.current();
        storage<PgTriple>(work, 2 * cols.size() + current.velocity.size(), 3);
        for (auto i : cols)
            v.push_back(current.velocity.at(i));
        zero.resize(v.size());
        full.resize(current.velocity.size());
        const auto rows = next.wake()->rows();
        storage<flow::MaterialPosition>(work, 2 * rows.size());
        for (const auto& row : rows) {
            work.charge();
            points.push_back({row.id, row.position});
            delta.push_back({row.id, {}});
        }
    }
    TransientInput input(const TransientParent::Owner& parent, const TransientParent& next,
                         EndpointForcing x) const {
        const auto& now = next.current();
        return {
            parent, next.grid().key, now.time, {{now.id, now.position}, {now.id, v}, x.external},
            points, x.wind,          x.origin};
    }
    TransientDirection direction(const TransientInput& x) const {
        const auto id = x.structure.position.id;
        return {x.parent, x.key, {{id, zero}, {id, zero}, {id, full}}, delta, {}, {}};
    }
};
void validate_load(const TransientModel& m, EndpointForcing force, Work& work) {
    const auto& chart = m.plate.trial.chart;
    validate(force.external, chart.data().id, chart.equations().data().columns, work);
}
} // namespace
numeric::Result<EndpointLayout> endpoint_layout(const ReplayedEndpoint& endpoint,
                                                EndpointForcing force, const EndpointPolicy& policy,
                                                Bytes image, EndpointHistoryLimits limits,
                                                const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.work, stop};
        work.charge();
        require(image.size() <= limits.bytes, limit);
        require(image.size() >= trailer);
        const auto& a = endpoint.action;
        require(a.candidate && a.parent, Code::InvalidInput);
        const auto epoch = a.candidate->wake()->epoch().value;
        const auto payload = image.first(image.size() - trailer);
        require(std::ranges::equal(checksum(payload, work), image.last(trailer)));
        Reader in{work, payload};
        require(in.word() == tag(policy) && in.word() == epoch &&
                in.word() == a.candidate->grid().key.trial &&
                in.word() == a.parent->grid().key.trial);
        EndpointLayout out;
        const auto capacity = payload.size() / 16;
        work.reserve<Size>(capacity);
        out.pairs.reserve(capacity);
        auto position = [&] { return payload.size() - in.bytes.size(); };
        auto scan = [&](auto write) {
            Record w{{work, in.bytes.size(), nullptr}, &out, payload.size()};
            write(w);
            (void)in.raw(in.bytes.size() - w.remaining);
        };
        scan([&](Record& w) {
            w.policy(policy);
            w.forcing(force);
        });
        Size start = 0;
        auto finish = [&](unsigned index) {
            out.lengths[index] = position() - start;
            start = position();
        };
        auto blocks = [&](unsigned index, const TransientParent& state) {
            const auto n = in.word();
            require(n <= limits.start.blocks.plate.payload_bytes, limit);
            finish(index);
            (void)in.raw(n);
            finish(index + 1);
            const auto length = in.word();
            require(length <= limits.start.blocks.wake_bytes, limit);
            const auto base = position();
            const auto wake = in.raw(length);
            work.reserve<Size>(length / 16);
            const auto offsets = take(flow::wake_pair_offsets(
                *state.wake(), {state.grid().key.generation}, wake, length / 16, stop));
            for (auto offset : offsets) {
                work.charge();
                out.pairs.push_back(base + offset);
            }
            finish(index + 2);
        };
        if (epoch == 1) {
            const auto size = in.word();
            const auto begin = position();
            require(size <= limits.start.bytes, limit);
            (void)in.raw(40); // initial codec tag and model id
            blocks(0, *a.parent);
            const auto rates = in.word();
            require(rates == a.parent->initial().size());
            for (Size i = 0; i < rates; ++i) {
                (void)in.word();
                out.pairs.push_back(position());
                (void)in.raw(16);
            }
            for (unsigned i = 0; i < 6; ++i) {
                out.pairs.push_back(position());
                (void)in.raw(16);
            }
            require(position() - begin <= size);
            (void)in.raw(size - (position() - begin));
        } else {
            blocks(0, *a.parent);
            (void)in.raw(trailer);
        }
        blocks(3, *a.candidate);
        (void)in.raw(trailer);
        scan([&](Record& w) { w.output(a, endpoint.recovered); });
        require(in.bytes.empty());
        finish(6);
        out.lengths.back() += trailer;
        return out;
    });
}
numeric::Result<ReplayedEndpoint> restore_endpoint(const TransientModel& m, transfer::Key key,
                                                   aero::ReleaseEpoch epoch, EndpointForcing force,
                                                   Bytes input, const EndpointPolicy& policy,
                                                   EndpointHistoryLimits limits,
                                                   const std::stop_token& stop,
                                                   const InitialForcing* expected_start) noexcept {
    return attempt([&] {
        Work work{limits.work, stop};
        require(input.size() <= limits.bytes, limit);
        require(input.size() >= trailer);
        const auto payload = input.first(input.size() - trailer);
        require(std::ranges::equal(checksum(payload, work), input.last(trailer)));
        Reader in{work, payload};
        require(in.word() == tag(policy), incompatible);
        require(epoch.value && in.word() == epoch.value && in.word() == key.trial,
                Code::StaleGeneration);
        auto prior_key = key;
        prior_key.trial = in.word();
        validate_load(m, force, work);
        const auto& r = policy.recovery;
        verify(in, incompatible, [&](Record& w) {
            w.policy(policy);
            w.forcing(force);
        });
        TransientParent::Owner parent;
        if (epoch.value == 1) {
            require(prior_key == m.grid.key, Code::StaleGeneration);
            const auto size = in.word();
            require(size <= limits.start.bytes, limit);
            const auto record = in.raw(size);
            if (policy.material)
                parent = take(restore_material_history(m, record, *policy.material, policy.initial,
                                                       limits.start, stop, expected_start))
                             .parent;
            else
                parent = take(restore_initial_history(m, record, policy.initial, limits.start, stop,
                                                      expected_start))
                             .parent;
        } else {
            auto previous = read_stencil(in, limits.start.blocks);
            parent = take(restore_transient_parent(m, prior_key, {epoch.value - 1}, previous,
                                                   r.transient, limits.start.blocks, stop));
        }
        const auto& sheet = parent->wake()->prescribed_sheet();
        // After epoch one there is no t=0 block. A caller can pass
        // an unrelated Case when sealing a later accepted stencil.
        const auto free_rows = parent->wake()->free_intervals();
        require((sheet || free_rows) == static_cast<bool>(policy.material), incompatible);
        if (free_rows) {
            const auto* free = std::get_if<FreeEquilibrium>(&policy.material->equilibrium);
            require(free && !sheet && free_rows == free->branch.conditions.intervals, incompatible);
        } else if (sheet) {
            const auto* prescribed = std::get_if<Equilibrium>(&policy.material->equilibrium);
            require(prescribed && sheet->intervals == prescribed->conditions.intervals,
                    incompatible);
            const auto& c = prescribed->conditions;
            Rational error{};
            for (unsigned k = 0; k < 3; ++k) {
                const auto v = grid::pack(c.transport[k], error,
                                          policy.initial.transient.mapping.conversion.speed);
                require(v.hi == sheet->velocity[k].hi && v.lo == sheet->velocity[k].lo,
                        incompatible);
            }
        }
        auto record = read_stencil(in, limits.start.blocks);
        auto next = take(restore_transient_parent(m, key, epoch, record, r.transient,
                                                  limits.start.blocks, stop));
        EndpointState state(m, *next, work);
        const auto x = state.input(parent, *next, force);
        auto a = take(transient_action(m, x, state.direction(x), r.transient, stop));
        const auto rebuilt =
            take(save_transient_parent(m, a, r.transient, limits.start.blocks, stop));
        require(rebuilt.digest == record.digest);
        auto result = take(recover_endpoint(m, x, a, r, stop));
        verify(in, corrupt, [&](Record& w) { w.output(a, result); });
        require(in.bytes.empty());
        return ReplayedEndpoint{std::move(record), std::move(a), std::move(result)};
    });
}
numeric::Result<PlateBytes> save_endpoint(const TransientModel& m, Predecessor previous,
                                          EndpointForcing force, const TransientAction& a,
                                          const EndpointPolicy& policy,
                                          EndpointHistoryLimits limits,
                                          const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.work, stop};
        require(a.parent && a.candidate, Code::InvalidInput);
        validate_load(m, force, work);
        const auto& r = policy.recovery;
        const auto key = a.candidate->grid().key;
        const auto epoch = a.candidate->wake()->epoch();
        require(epoch.value && (epoch.value == 1) == std::holds_alternative<Bytes>(previous),
                Code::InvalidInput);
        const auto current =
            take(save_transient_parent(m, a, r.transient, limits.start.blocks, stop));
        EndpointState state(m, *a.candidate, work);
        const auto x = state.input(a.parent, *a.candidate, force);
        const auto out = take(recover_endpoint(m, x, a, r, stop));
        require(limits.bytes >= trailer, limit);
        auto result = encode(work, limits.bytes - trailer, [&](Record& w) {
            w.word(tag(policy));
            w.word(epoch.value);
            w.word(key.trial);
            w.word(a.parent->grid().key.trial);
            w.policy(policy);
            w.forcing(force);
            if (epoch.value == 1)
                w.block(std::get<Bytes>(previous));
            else
                w.stencil(std::get<std::reference_wrapper<const ParentHistory>>(previous).get());
            w.stencil(current);
            w.output(a, out);
        });
        const auto hash = checksum(result, work);
        storage<unsigned char>(work, trailer);
        result.insert(result.end(), hash.begin(), hash.end());
        // Verify the exact image before returning it. This catches mixing a
        // predecessor from another branch, including after a rejected trial.
        (void)take(restore_endpoint(m, key, epoch, force, result, policy, limits, stop));
        return result;
    });
}
} // namespace uvlas::coupled::j1
