#include "coupled/test_recovery_trial.hpp"
#include "io/endpoint_chunks.hpp"

#include <boost/hash2/sha2.hpp>

#include <bit>
#include <set>

namespace {
namespace io = uvlas::io;
using U = std::uint64_t;
using Chunk = io::CheckpointChunk;
using Z = boost::multiprecision::cpp_int;
using Chunks = std::vector<Chunk>;
constexpr io::EndpointChunkLimits capacity{256, 10000000, 32000000, cap};
U word(const Chunk& c, U i = 0) {
    U v = 0;
    for (unsigned k = 0; k < 8; ++k)
        v |= U(c.bytes.at(8 * i + k)) << (8 * k);
    return v;
}
const Chunk& at(const Chunks& chunks, std::string_view name) {
    const auto it = std::ranges::find(chunks, name, &Chunk::name);
    REQUIRE(it != chunks.end());
    return *it;
}
Q exact(const Chunk& data, const Chunk& table, U i) {
    REQUIRE(table.dtype == io::ChunkType::U64);
    const auto sign = word(table, i * 4), first = word(table, i * 4 + 1),
               mid = word(table, i * 4 + 2), end = word(table, i * 4 + 3);
    REQUIRE(sign <= 1);
    REQUIRE(first <= mid);
    REQUIRE(mid < end);
    REQUIRE(end <= data.bytes.size() / 8);
    const auto unpack = [&](U a, U b) {
        Z v = 0;
        while (a < b) {
            v <<= 64;
            v += word(data, --b);
        }
        return v;
    };
    auto x = unpack(first, mid);
    if (sign)
        x = -x;
    const auto y = unpack(mid, end);
    const Q value(x, y);
    REQUIRE(numerator(value) == x);
    REQUIRE(denominator(value) == y);
    return value;
}
std::array<unsigned char, 32> digest(const Chunk& c) {
    boost::hash2::sha2_256 h;
    h.update(c.bytes.data(), c.bytes.size());
    std::array<unsigned char, 32> d{};
    std::ranges::copy(h.result(), d.begin());
    return d;
}
void box(const Chunks& c, const std::string& name, U i, const P1Enclosure& x) {
    const auto& hi = at(c, name + "_hi");
    const auto& lo = at(c, name + "_lo");
    const auto& radius = at(c, name + "_radius");
    const auto& power = at(c, name + "_exponent");
    REQUIRE(hi.dtype == io::ChunkType::F64);
    REQUIRE(lo.dtype == io::ChunkType::F64);
    REQUIRE(radius.dtype == io::ChunkType::F64);
    REQUIRE(power.dtype == io::ChunkType::I64);
    REQUIRE(word(hi, i) == std::bit_cast<U>(x.center.hi));
    REQUIRE(word(lo, i) == std::bit_cast<U>(x.center.lo));
    REQUIRE(word(radius, i) == std::bit_cast<U>(x.radius));
    REQUIRE(word(power, i) == static_cast<U>(x.exponent));
}
TEST_CASE("Typed endpoint chunks keep exact PG work, physical IDs and P1 enclosures",
          "[IO4-06][J1-D08][UW-D03]") {
    Trial t;
    t.key.trial = (U(1) << 62) + 17;
    const auto first = t.run();
    const auto& eq = t.p.chart.equations().data();
    const auto row = t.p.chart.data().pivots.front().original;
    const Z base = Z(1) << 134;
    const PgTriple lambda{Q(-base - 7, base * 2 + 1), Q(2), Q(-3)};
    PgValues support = t.zero;
    for (const auto& term : eq.entries(row))
        for (unsigned k = 0; k < 3; ++k)
            support[term.column][k] -= term.weight * lambda[k];
    for (U i = 0; i < t.f.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            t.f[i][k] = -first.aerodynamic.value.force[i][k] - support[i][k];
    const auto a = t.run();
    auto r = take(j1::recover_endpoint(t.model, t.input(), a, budget));
    REQUIRE(r.lambda_bal[row] == lambda);
    REQUIRE(r.support == support);
    auto chunks = take(io::endpoint_chunks(t.model, a, r, capacity));
    REQUIRE(std::ranges::is_sorted(chunks, {}, &Chunk::name));
    U total = 0, largest = 0;
    std::set<std::string> names;
    for (const auto& c : chunks) {
        REQUIRE(names.insert(c.name).second);
        REQUIRE(c.name.starts_with("j1_"));
        REQUIRE(c.name.size() <= 64);
        REQUIRE(c.name.find_first_not_of("abcdefghijklmnopqrstuvwxyz0123456789_-") ==
                std::string::npos);
        REQUIRE(c.sha256 == digest(c));
        U bytes = 8;
        for (auto d : c.shape) {
            REQUIRE(d >= 0);
            bytes *= static_cast<U>(d);
        }
        REQUIRE(c.bytes.size() == bytes);
        total += bytes;
        largest = std::max(largest, bytes);
    }
    REQUIRE(word(at(chunks, "j1_version_model_generation_patch_basis_trial_epoch"), 5) ==
            t.key.trial);
    REQUIRE(word(at(chunks, "j1_quality_recovered")) == 1);
    REQUIRE(word(at(chunks, "j1_constraint_id_left_has_right_right_ordinal_piece_degree"),
                 7 * row) == 38);
    REQUIRE(word(at(chunks, "j1_lambda_m_power"), row) ==
            static_cast<U>(eq.original[row].row.field));
    const auto& data = at(chunks, "j1_exact_limbs");
    REQUIRE(exact(data, at(chunks, "j1_time_s"), 0) == Q(1, 2));
    for (U i = 0; i < 3; ++i)
        REQUIRE(exact(data, at(chunks, "j1_lambda_bal_n_mk"), 3 * row + i) == lambda[i]);
    const auto& reaction = at(chunks, "j1_support_n");
    const auto& load = at(chunks, "j1_total_force_n");
    const auto& uncertainty = at(chunks, "j1_force_width_n");
    REQUIRE(reaction.shape ==
            std::vector<std::int64_t>{static_cast<std::int64_t>(t.f.size()), 3, 4});
    for (U i = 0; i < t.f.size(); ++i)
        for (U k = 0; k < 3; ++k) {
            REQUIRE(exact(data, reaction, 3 * i + k) == support[i][k]);
            REQUIRE(exact(data, load, 3 * i + k) == -support[i][k]);
            REQUIRE(exact(data, uncertainty, 3 * i + k) == r.force_width[i][k]);
        }
    const auto& f = a.flow.value;
    REQUIRE(std::abs(center(f.rows.front().rate) - 3 * f.rows.front().equation.circulation) <
            1e-14);
    REQUIRE(chunks.size() == 105);
    REQUIRE(word(at(chunks, "j1_gamma_m2_s_hi")) ==
            std::bit_cast<U>(f.rows.front().equation.circulation));
    REQUIRE(word(at(chunks, "j1_gamma_m2_s_lo")) == 0);
    box(chunks, "j1_dh_gamma_m2_s2", 0, f.rows.front().rate);
    box(chunks, "j1_flow_residual_m_s", 0, f.rows.front().equation.residual);
    for (U k = 0; k < 3; ++k) {
        box(chunks, "j1_force_n", k, f.force[k]);
        box(chunks, "j1_moment_n_m", k, f.moment[k]);
        for (U i = 0; i < f.vertices.size(); ++i)
            box(chunks, "j1_vertex_force_n", 3 * i + k, f.vertices[i].force[k]);
        for (U i = 0; i < f.edges.size(); ++i)
            box(chunks, "j1_edge_force_n", 3 * i + k, f.edges[i].load.force[k]);
        for (U i = 0; i < f.triangles.size(); ++i)
            box(chunks, "j1_triangle_force_n", 3 * i + k, f.triangles[i].force[k]);
    }
    const io::EndpointChunkLimits bound{chunks.size(), largest, total, cap};
    std::ranges::reverse(chunks);
    REQUIRE(io::check_endpoint_chunks(t.model, a, r, chunks, bound));
    for (auto field : {&io::EndpointChunkLimits::chunks, &io::EndpointChunkLimits::chunk_bytes,
                       &io::EndpointChunkLimits::total_bytes}) {
        auto short_cap = bound;
        --(short_cap.*field);
        const auto refused = io::endpoint_chunks(t.model, a, r, short_cap);
        REQUIRE_FALSE(refused);
        REQUIRE(refused.error().code == Code::ResourceExceeded);
    }
    const auto reject = [&](Code reason = Code::CheckpointCorrupt) {
        const auto check = io::check_endpoint_chunks(t.model, a, r, chunks, capacity);
        REQUIRE_FALSE(check);
        REQUIRE(check.error().code == reason);
    };
    const auto it = std::ranges::find(chunks, "j1_dh_gamma_m2_s2_lo", &Chunk::name);
    REQUIRE(it != chunks.end());
    auto& rate = *it;
    const auto saved = rate;
    rate.bytes[0] ^= 1;
    reject();
    rate.sha256 = digest(rate);
    reject();
    rate = saved;
    rate.dtype = io::ChunkType::I64;
    reject(Code::CheckpointIncompatible);
    rate = saved;
    rate.shape.push_back(1);
    reject();
    rate = saved;
    rate.sha256[0] ^= 1;
    reject();
    rate = saved;
    chunks.back() = chunks.front();
    reject();
    chunks.pop_back();
    reject();
    std::stop_source source;
    source.request_stop();
    auto cancelled = io::endpoint_chunks(t.model, a, r, bound, source.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    r.support.front()[0] += 1;
    REQUIRE_FALSE(io::endpoint_chunks(t.model, a, r, capacity));
}
} // namespace
