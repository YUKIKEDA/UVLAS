#include "io/endpoint_chunks.hpp"

#include "structure/pg_history_detail.hpp"

#include <bit>
#include <cmath>
#include <limits>

namespace uvlas::io {
namespace {
using namespace structure;
using namespace structure::shell::history_detail;
namespace j1 = coupled::j1;
using U = std::uint64_t;
using I = std::int64_t;
using Chunks = std::vector<CheckpointChunk>;
using Box = aero::detail::P1Enclosure;
using Pair = numeric::WordPair;
using enum ChunkType;
U bits(double x) {
    require(std::isfinite(x), Code::Nonfinite);
    return std::bit_cast<U>(x);
}
bool same(Pair a, Pair b) {
    return bits(a.hi) == bits(b.hi) && bits(a.lo) == bits(b.lo);
}
bool same(const Box& a, const Box& b) {
    return same(a.center, b.center) && bits(a.radius) == bits(b.radius) && a.exponent == b.exponent;
}
void append(std::vector<unsigned char>& dst, U x) {
    for (unsigned i = 0; i < 8; ++i) {
        dst.push_back(static_cast<unsigned char>(x & 255U));
        x >>= 8;
    }
}
struct Output {
    EndpointChunkLimits cap;
    Work work;
    Chunks chunks{};
    std::vector<unsigned char> limbs{};
    void charge(U n) {
        require(n <= cap.total_bytes && n <= cap.chunk_bytes, limit);
        work.reserve<unsigned char>(n);
        cap.total_bytes -= n;
    }
    CheckpointChunk& create(std::string name, ChunkType dtype, std::initializer_list<U> axes) {
        require(chunks.size() < cap.chunks, limit);
        work.reserve<CheckpointChunk>(2);
        work.reserve<char>(name.size() + 1);
        work.reserve<I>(axes.size());
        auto& chunk = chunks.emplace_back();
        chunk.name = std::move(name);
        chunk.dtype = dtype;
        chunk.shape.reserve(axes.size());
        for (auto d : axes) {
            require(std::in_range<I>(d), limit);
            chunk.shape.push_back(static_cast<I>(d));
        }
        return chunk;
    }
    template <class F>
    void table(std::string name, ChunkType type, U n, U width, const F& value) {
        auto& chunk =
            create(std::move(name), type,
                   width == 1 ? std::initializer_list<U>{n} : std::initializer_list<U>{n, width});
        require(width && n <= chunk.bytes.max_size() / 8 / width, limit);
        const U bytes = n * width * 8;
        charge(bytes);
        chunk.bytes.reserve(bytes);
        for (U i = 0; i < n; ++i) {
            work.charge();
            for (U j = 0; j < width; ++j)
                append(chunk.bytes, value(i, j));
        }
    }
    template <class F>
    void pairs(const std::string& name, U n, U width, const F& get) {
        table(name + "_hi", F64, n, width, [&](U i, U j) { return bits(get(i, j).hi); });
        table(name + "_lo", F64, n, width, [&](U i, U j) { return bits(get(i, j).lo); });
    }
    template <class F>
    void boxes(const std::string& name, U n, U width, const F& get) {
        pairs(name, n, width, [&](U i, U j) { return get(i, j).center; });
        table(name + "_radius", F64, n, width, [&](U i, U j) {
            const auto r = get(i, j).radius;
            require(r >= 0, Code::PrecisionUnresolved);
            return bits(r);
        });
        table(name + "_exponent", I64, n, width,
              [&](U i, U j) { return static_cast<U>(get(i, j).exponent); });
    }
    // Each exact value has [negative, numerator begin, denominator begin,
    // end] in units of u64 limbs. The least significant limb comes first.
    // Zero has no numerator limbs. Denominators are positive and reduced.
    void magnitude(const Z& x) {
        if (x == 0)
            return;
        const U words = 1 + boost::multiprecision::msb(abs(x)) / 64;
        require(words <= (cap.chunk_bytes - limbs.size()) / 8 &&
                    words <= (limbs.max_size() - limbs.size()) / 8,
                limit);
        charge(8 * words);
        work.reserve<unsigned char>(8 * words);
        const auto& b = x.backend();
        constexpr U width = sizeof(boost::multiprecision::limb_type);
        static_assert(width == 4 || width == 8);
        for (U i = 0; i < words; ++i) {
            work.charge();
            U v = 0;
            for (U j = 0; j < 8 / width; ++j) {
                const auto k = i * (8 / width) + j;
                if (k < b.size())
                    v |= static_cast<U>(b.limbs()[k]) << (j * width * 8);
            }
            append(limbs, v);
        }
    }
    void rational(std::vector<unsigned char>& dst, const Q& x, bool nonnegative) {
        work.check(x);
        require(!nonnegative || x >= 0, Code::PrecisionUnresolved);
        append(dst, x < 0 ? 1 : 0);
        append(dst, limbs.size() / 8);
        magnitude(numerator(x));
        append(dst, limbs.size() / 8);
        magnitude(denominator(x));
        append(dst, limbs.size() / 8);
    }
    void scalar(std::string name, const Q& x, bool nonnegative = true) {
        auto& chunk = create(std::move(name), U64, {4});
        charge(32);
        chunk.bytes.reserve(32);
        rational(chunk.bytes, x, nonnegative);
    }
    void triples(std::string name, const PgValues& v, U n, bool nonnegative = false) {
        require(v.size() == n, Code::InvalidInput);
        auto& chunk = create(std::move(name), U64, {n, 3, 4});
        require(n <= chunk.bytes.max_size() / 96, limit);
        charge(n * 96);
        chunk.bytes.reserve(n * 96);
        for (const auto& row : v)
            for (const auto& x : row)
                rational(chunk.bytes, x, nonnegative);
    }
    Chunks finish() {
        create("j1_exact_limbs", U64, {limbs.size() / 8}).bytes = std::move(limbs);
        std::ranges::sort(chunks, {}, &CheckpointChunk::name);
        for (auto& c : chunks)
            c.sha256 = checksum(c.bytes, work);
        work.charge();
        return std::move(chunks);
    }
};
void structural(Output& out, const j1::TransientModel& model, const j1::TransientAction& a,
                const j1::RecoveredEndpoint& r) {
    const auto& chart = model.plate.trial.chart;
    const auto& eq = chart.equations();
    const auto& g = eq.data();
    const auto n = g.columns;
    const auto& free = chart.data().free_columns;
    const auto& d = a.structure.value;
    const auto m = g.original.size();
    require(g.blocks.size() == 1 && r.candidate->current().id == chart.data().id &&
                r.dh_v == d.balance.acceleration &&
                r.internal_width == a.structure.internal_width &&
                r.force_width == a.aerodynamic.value.width,
            Code::StaleGeneration);
    const auto& key = r.candidate->grid().key;
    const std::array<U, 7> state{1,
                                 key.model,
                                 key.generation,
                                 key.patch,
                                 key.basis,
                                 key.trial,
                                 r.candidate->wake()->epoch().value};
    out.table("j1_version_model_generation_patch_basis_trial_epoch", U64, 1, state.size(),
              [&](U, U j) { return state[j]; });
    out.table("j1_quality_recovered", U64, 1, 1, [](U, U) { return 1ULL; });
    out.scalar("j1_time_s", r.candidate->current().time);
    out.scalar("j1_step_s", model.plate.step);
    out.table("j1_pg_column", U64, n, 1, [](U i, U) { return i; });
    out.table("j1_pg_free_column", U64, free.size(), 1, [&](U i, U) { return free[i]; });
    out.table("j1_chart_id", U64, 1, 4, [&](U, U j) {
        U word = 0;
        for (unsigned k = 0; k < 8; ++k)
            word |= U(chart.data().id.at(8 * j + k)) << (8 * k);
        return word;
    });
    // Cq has units m^(1-k) for thickness power k. The conjugate
    // multiplier has units N*m^k. Preserve original rows including zeros.
    out.table("j1_constraint_id_left_has_right_right_ordinal_piece_degree", U64, m, 7,
              [&](U i, U j) {
                  const auto& x = g.original[i];
                  return std::array<U, 7>{x.physical,          x.left,    x.right.has_value(),
                                          x.right.value_or(0), x.ordinal, x.row.piece,
                                          x.row.degree}[j];
              });
    out.table("j1_lambda_m_power", U64, m, 1,
              [&](U i, U) { return static_cast<U>(g.original[i].row.field); });
    out.triples("j1_lambda_bal_n_mk", r.lambda_bal, m);
    out.triples("j1_support_n", r.support, n);
    out.triples("j1_total_force_n", r.total_force, n);
    out.triples("j1_force_width_n", r.force_width, n, true);
    out.scalar("j1_internal_width_n", r.internal_width);
    out.triples("j1_a_bal_m_s2", r.a_bal, n);
    out.triples("j1_dh_v_m_s2", r.dh_v, n);
    out.triples("j1_a_bal_minus_dh_v_m_s2", r.difference, n);
    out.triples("j1_kinematic_m_s", d.kinematic, free.size());
    out.triples("j1_balance_n", d.balance.original, n);
    out.triples("j1_free_force_n", d.balance.dual.free_force, free.size());
    out.triples("j1_dual_lambda_n_mk", d.balance.dual.lambda, m);
    out.triples("j1_discrete_support_n", d.balance.support, n);
    out.triples("j1_reduced_width_n", a.reduced_width, free.size(), true);
    out.triples("j1_air_n", a.aerodynamic.value.force, n);
    out.triples("j1_air_width_n", a.aerodynamic.value.width, n, true);
    out.scalar("j1_mapping_width_m", a.mapping_error.metres);
    out.scalar("j1_mapping_width_m_s", a.mapping_error.speed);
    out.scalar("j1_mapping_tangent_width_m", a.mapping_error.tangent);
    out.scalar("j1_mapping_coefficient_width", a.mapping_error.coefficient);
    const auto ct = eq.transpose({g.id, r.lambda_bal}, out.cap.work, out.work.stop);
    if (!ct)
        throw ct.error();
    for (U i = 0; i < n; ++i) {
        out.work.charge();
        for (unsigned j = 0; j < 3; ++j)
            require(r.support[i][j] == -(*ct)[i][j] &&
                        r.a_bal[i][j] - r.dh_v[i][j] == r.difference[i][j],
                    Code::InvalidInput);
    }
}
void aerodynamic(Output& out, const j1::TransientAction& a, const j1::RecoveredEndpoint& r) {
    const auto& f = a.flow.value;
    const auto n = r.rows.size();
    const auto gamma = f.candidate->circulation();
    require(n && n == f.rows.size() && n == gamma.size(), Code::InvalidInput);
    out.work.reserve<unsigned char>(n);
    std::vector<unsigned char> seen(n);
    for (U i = 0; i < n; ++i) {
        out.work.charge();
        const auto& row = r.rows[i];
        const auto& old = f.rows[i];
        const auto& x = row.equation.station;
        const auto& y = old.equation.station;
        require(x.face.value < n && !seen[x.face.value] && x.face == y.face &&
                    x.face == gamma[i].face &&
                    bits(row.equation.circulation) == bits(old.equation.circulation) &&
                    Q(row.equation.circulation) == Q(gamma[i].gamma.hi) + Q(gamma[i].gamma.lo) &&
                    same(row.rate, old.rate) && same(row.equation.residual, old.equation.residual),
                Code::StaleGeneration);
        seen[x.face.value] = 1;
        for (unsigned j = 0; j < 3; ++j)
            require(same(x.location[j], y.location[j]) &&
                        same(x.chord_tangent[j], y.chord_tangent[j]) &&
                        same(x.span_tangent[j], y.span_tangent[j]) &&
                        same(x.surface_velocity[j], y.surface_velocity[j]),
                    Code::StaleGeneration);
    }
    out.table("j1_face_id", U64, n, 1, [&](U i, U) { return gamma[i].face.value; });
    out.pairs("j1_gamma_m2_s", n, 1, [&](U i, U) { return gamma[i].gamma; });
    out.boxes("j1_dh_gamma_m2_s2", n, 1, [&](U i, U) { return r.rows[i].rate; });
    out.boxes("j1_flow_residual_m_s", n, 1, [&](U i, U) { return r.rows[i].equation.residual; });
    out.pairs("j1_station_m", n, 3,
              [&](U i, U j) { return r.rows[i].equation.station.location[j]; });
    out.pairs("j1_station_chord_m", n, 3,
              [&](U i, U j) { return r.rows[i].equation.station.chord_tangent[j]; });
    out.pairs("j1_station_span_m", n, 3,
              [&](U i, U j) { return r.rows[i].equation.station.span_tangent[j]; });
    out.pairs("j1_station_velocity_m_s", n, 3,
              [&](U i, U j) { return r.rows[i].equation.station.surface_velocity[j]; });
    const auto& e = f.edges;
    const auto& t = f.triangles;
    const auto& v = f.vertices;
    const auto& g = f.generalized;
    out.table("j1_edge_id_first_last", U64, e.size(), 3, [&](U i, U j) {
        const auto& edge = e[i].load;
        return std::array<U, 3>{edge.edge.value, edge.first.value, edge.last.value}[j];
    });
    out.boxes("j1_edge_location_m", e.size(), 3, [&](U i, U j) { return e[i].location[j]; });
    out.boxes("j1_edge_induced_m_s", e.size(), 3, [&](U i, U j) { return e[i].load.induced[j]; });
    out.boxes("j1_edge_force_n", e.size(), 3, [&](U i, U j) { return e[i].load.force[j]; });
    out.table("j1_triangle_face_facet", U64, t.size(), 2,
              [&](U i, U j) { return j ? t[i].facet.value : t[i].face.value; });
    out.boxes("j1_triangle_location_m", t.size(), 3, [&](U i, U j) { return t[i].location[j]; });
    out.boxes("j1_triangle_area_m2", t.size(), 3, [&](U i, U j) { return t[i].area[j]; });
    out.boxes("j1_triangle_force_n", t.size(), 3, [&](U i, U j) { return t[i].force[j]; });
    out.table("j1_vertex_id", U64, v.size(), 1, [&](U i, U) { return v[i].point.value; });
    out.boxes("j1_vertex_force_n", v.size(), 3, [&](U i, U j) { return v[i].force[j]; });
    out.table("j1_coordinate_id", U64, g.size(), 1, [&](U i, U) { return g[i].coordinate.value; });
    out.boxes("j1_coordinate_force_n", g.size(), 1, [&](U i, U) { return g[i].force; });
    out.pairs("j1_moment_origin_m", 1, 3, [&](U, U j) { return f.origin[j]; });
    out.pairs("j1_wind_m_s", 1, 3, [&](U, U j) { return f.wind[j]; });
    out.boxes("j1_force_n", 1, 3, [&](U, U j) { return f.force[j]; });
    out.boxes("j1_moment_n_m", 1, 3, [&](U, U j) { return f.moment[j]; });
    out.boxes("j1_power_w", 1, 1, [&](U, U) { return f.power; });
    out.boxes("j1_explicit_power_w", 1, 1, [&](U, U) { return f.explicit_power; });
}
} // namespace

numeric::Result<Chunks> endpoint_chunks(const j1::TransientModel& model,
                                        const j1::TransientAction& action,
                                        const j1::RecoveredEndpoint& endpoint,
                                        EndpointChunkLimits caps,
                                        const std::stop_token& stop) noexcept {
    return attempt([&] {
        Output out{caps, {caps.work, stop}};
        out.work.charge();
        const auto& p = endpoint.candidate;
        require(p && action.candidate == p && p->matches_model(model) &&
                    p->wake() == action.flow.value.candidate && p->wake()->transport_converged() &&
                    p->grid().key == action.aerodynamic.key &&
                    p->current().time == p->wake()->epoch().value * model.plate.step,
                Code::StaleGeneration);
        structural(out, model, action, endpoint);
        aerodynamic(out, action, endpoint);
        return out.finish();
    });
}
numeric::Result<void> check_endpoint_chunks(const j1::TransientModel& model,
                                            const j1::TransientAction& action,
                                            const j1::RecoveredEndpoint& endpoint,
                                            std::span<const CheckpointChunk> chunks,
                                            EndpointChunkLimits caps,
                                            const std::stop_token& stop) noexcept {
    auto expected = endpoint_chunks(model, action, endpoint, caps, stop);
    if (!expected)
        return std::unexpected(expected.error());
    const auto result = attempt([&] {
        Work work{caps.work, stop};
        require(chunks.size() <= caps.chunks, limit);
        require(chunks.size() == expected->size());
        work.reserve<unsigned char>(chunks.size());
        std::vector<unsigned char> seen(chunks.size());
        for (const auto& c : chunks) {
            work.charge();
            require(c.bytes.size() <= caps.chunk_bytes && c.bytes.size() <= caps.total_bytes,
                    limit);
            caps.total_bytes -= c.bytes.size();
            require(c.name.size() <= 64);
            const auto it = std::ranges::lower_bound(*expected, c.name, {}, &CheckpointChunk::name);
            require(it != expected->end() && it->name == c.name);
            const auto index = static_cast<U>(it - expected->begin());
            require(!seen[index]);
            seen[index] = 1;
            require(c.dtype == it->dtype, incompatible);
            require(c.shape == it->shape && c.bytes.size() == it->bytes.size() &&
                    c.sha256 == it->sha256);
            Bytes a = c.bytes, b = it->bytes;
            while (!a.empty()) {
                const auto n = std::min<std::size_t>(a.size(), 65536);
                work.charge(n);
                require(std::ranges::equal(a.first(n), b.first(n)));
                a = a.subspan(n);
                b = b.subspan(n);
            }
        }
        work.charge();
        return true;
    });
    if (!result)
        return std::unexpected(result.error());
    return {};
}
} // namespace uvlas::io
