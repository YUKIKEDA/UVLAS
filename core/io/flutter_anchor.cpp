#include "io/case_history.hpp"
#include "structure/pg_history_detail.hpp"

#include <bit>
#include <cmath>
#include <limits>
#include <string>

namespace uvlas::io {
namespace {
using namespace structure::shell::history_detail;
namespace j1 = coupled::j1;
using U = std::uint64_t;
std::string anchor_name(CaseHistory::AnchorSlot slot, U branch, U generation) {
    if (slot == CaseHistory::AnchorSlot::Trial) {
        require(generation != 0, Code::InvalidInput);
        return "flutter_point_v1_" + std::to_string(generation);
    }
    require(slot == CaseHistory::AnchorSlot::Branch, Code::InvalidInput);
    return "flutter_anchor_v1_" + std::to_string(branch);
}
constexpr U version = 1;
template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
template <class F>
auto guarded(const F& f) noexcept -> numeric::Result<decltype(f())> {
    try {
        return f();
    } catch (const Failure& e) {
        return std::unexpected(e);
    } catch (Code c) {
        return std::unexpected(Failure(c, "flutter.anchor"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(limit, "flutter.anchor"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(limit, "flutter.anchor"));
    } catch (...) {
        return std::unexpected(Failure(corrupt, "flutter.anchor"));
    }
}
U bits(double x) {
    require(std::isfinite(x), Code::Nonfinite);
    return std::bit_cast<U>(x);
}
double number(Reader& input) {
    const auto x = std::bit_cast<double>(input.word());
    require(std::isfinite(x));
    return x;
}
bool flag(Reader& input) {
    const auto n = input.word();
    require(n <= 1);
    return n == 1;
}
void encode(Writer& out, const CaseHistory::Anchor& anchor, U branch, U remaining) {
    const auto& eq = anchor.equilibrium();
    const auto& b = eq.branch;
    const auto& a = b.conditions;
    const auto& k = a.key;
    out.word(version);
    for (auto v : {k.model, k.generation, k.patch, k.basis, k.trial, branch, remaining})
        out.word(v);
    out.scalar(anchor.speed());
    out.scalar(a.step);
    out.word(a.intervals);
    out.raw(b.chart);
    out.word(b.free.size());
    out.values(b.free);
    out.word(eq.wake.size());
    for (const auto& point : eq.wake) {
        out.word(point.id.value);
        for (auto x : point.current) {
            out.word(bits(x.hi));
            out.word(bits(x.lo));
        }
    }
    out.word(b.history.size());
    for (const auto& step : b.history) {
        for (double v : {step.force, step.change, step.observation, step.fraction})
            out.word(bits(v));
        out.word(step.actions);
    }
    const auto& t = anchor.tangent();
    out.word(t.has_value());
    if (t) {
        out.scalar(t->speed);
        out.word(t->previous_product.has_value());
        if (t->previous_product)
            out.scalar(*t->previous_product);
        out.word(t->high.size());
        require(t->high.size() == t->low.size(), Code::InvalidInput);
        for (std::size_t i = 0; i < t->high.size(); ++i) {
            out.word(bits(t->high[i]));
            out.word(bits(t->low[i]));
        }
    }
    // The remaining fields are witnesses, never solver inputs.
    const auto& state = b.solution;
    for (const auto* field : {&state.residual, &state.applied_width, &state.dual.free_force,
                              &state.free_width, &eq.transport.residual, &eq.transport.width}) {
        out.word(field->size());
        out.values(*field);
    }
    out.word(state.wing.rows.size());
    for (const auto& row : state.wing.rows) {
        out.word(row.station.face.value);
        out.word(bits(row.circulation));
        out.word(bits(row.residual.center.hi));
        out.word(bits(row.residual.center.lo));
        out.word(bits(row.residual.radius));
        out.word(static_cast<U>(row.residual.exponent));
    }
    const auto& proof = anchor.regularity();
    out.word(proof.has_value());
    if (proof) {
        const auto& r = proof->rank;
        out.word(static_cast<U>(r.kind));
        for (auto v : {r.state.lower, r.state.upper, r.augmented.lower, r.augmented.upper})
            out.word(v);
        out.word(r.contraction.has_value());
        if (r.contraction)
            out.scalar(*r.contraction);
    }
}
struct Seed {
    structure::PgValues free;
    std::vector<j1::AgePoint> wake;
    std::vector<j1::Step> history;
    std::optional<CaseHistory::Tangent> tangent;
    U remaining;
};
Seed decode(Reader& in, const StaticInput& input, coupled::transfer::Key key,
            const j1::NewtonLimits& solver) {
    const auto& plate = input.plate();
    const auto& data = plate.input().data();
    auto& work = in.work;
    require(in.word() == version, incompatible);
    for (auto v : {key.model, key.generation, key.patch, key.basis, key.trial, data.branch})
        require(in.word() == v, incompatible);
    Seed seed{};
    seed.remaining = in.word();
    require(input.numerics().execution.iterations <= seed.remaining, incompatible);
    require(in.scalar() == data.speed && in.scalar() == data.window->step &&
                in.word() == data.window->intervals,
            incompatible);
    require(std::ranges::equal(in.raw(plate.seed().id.size()), plate.seed().id), incompatible);
    const U n = plate.seed().values.size();
    require(n <= work.cap.rows, limit);
    require(in.word() == n);
    seed.free = in.values(n);
    const U width = static_cast<U>(data.spanwise) + 1;
    require(data.window->intervals <= work.cap.rows / width, limit);
    const U rows = width * data.window->intervals;
    require(in.word() == rows && rows && rows <= in.bytes.size() / 56);
    work.reserve<j1::AgePoint>(rows);
    seed.wake.resize(rows);
    for (auto& p : seed.wake) {
        p.id.value = in.word();
        for (auto& x : p.current)
            x = {number(in), number(in)};
    }
    const U count = in.word();
    require(count && count - 1 <= solver.iterations && count <= in.bytes.size() / 40);
    work.reserve<j1::Step>(count);
    seed.history.resize(count);
    for (auto& h : seed.history) {
        h.force = number(in);
        h.change = number(in);
        h.observation = number(in);
        h.fraction = number(in);
        const auto actions = in.word();
        require(std::in_range<unsigned>(actions) && h.force >= 0 && h.change >= 0 &&
                h.observation >= 0 && h.fraction >= 0 && h.fraction <= 1);
        h.actions = static_cast<unsigned>(actions);
    }
    const auto& first = seed.history.front();
    require(first.change == 0 && first.observation == 0 && first.fraction == 0 &&
            first.actions == 0);
    if (count > 1)
        require(seed.history.back().fraction == 1);
    if (flag(in)) {
        auto& t = seed.tangent.emplace();
        t.speed = in.scalar();
        require(t.speed > 0 && t.speed < data.speed);
        if (flag(in)) {
            t.previous_product = in.scalar();
            require(*t.previous_product > 0);
        }
        const auto m = in.word();
        require(m % 3 == 0 && m / 3 >= n && m / 3 - n == rows && m <= in.bytes.size() / 16);
        work.reserve<double>(m);
        work.reserve<double>(m);
        t.high.resize(m);
        t.low.resize(m);
        for (std::size_t i = 0; i < m; ++i) {
            t.high[i] = number(in);
            t.low[i] = number(in);
        }
    }
    return seed;
}
} // namespace
numeric::Result<CheckpointChunk>
CaseHistory::save_anchor(const Anchor& anchor, structure::PgTraceLimits cap, U chunk_bytes,
                         const std::stop_token& stop, AnchorSlot slot) noexcept {
    return guarded([&] {
        Work work{cap, stop};
        const auto name = anchor_name(slot, anchor.branch_,
                                      anchor.equilibrium().branch.conditions.key.generation);
        work.reserve<char>(name.size() + 1);
        work.reserve<std::int64_t>(1);
        const U budget = std::min(chunk_bytes, cap.bytes - work.bytes);
        Writer size{work, budget, nullptr};
        encode(size, anchor, anchor.branch_, anchor.remaining_);
        const U used = budget - size.remaining;
        const U pad = (8 - used % 8) % 8;
        require(pad <= size.remaining, limit);
        const U n = used + pad;
        work.reserve<unsigned char>(n);
        CheckpointChunk chunk{name, ChunkType::U64, {static_cast<std::int64_t>(n / 8)}, {}, {}};
        chunk.bytes.reserve(n);
        Writer out{work, used, &chunk.bytes};
        encode(out, anchor, anchor.branch_, anchor.remaining_);
        require(!out.remaining);
        chunk.bytes.resize(n, 0);
        chunk.sha256 = checksum(chunk.bytes, work);
        return chunk;
    });
}
numeric::Result<CaseHistory::Parent>
CaseHistory::restore_anchor(const StaticInput& input, coupled::transfer::Key key,
                            const StaticRunLimits& limits, const CheckpointChunk& chunk,
                            structure::PgTraceLimits cap, U chunk_bytes,
                            const std::stop_token& stop, AnchorSlot slot) noexcept {
    return guarded([&]() -> Parent {
        Work work{cap, stop};
        const auto& data = input.plate().input().data();
        require(data.free_transport && data.window &&
                    data.window->intervals == limits.wake_intervals && data.shell == key.patch,
                incompatible);
        auto current = input.numerics().execution;
        // An unbalanced seed must fail at the first residual check. Never
        // spend an iteration correcting a checkpoint into a different state.
        current.iterations = 0;
        auto clock = take(numeric::ExecutionBudget::start(input.validated_at(), current, {},
                                                          limits.host_nanoseconds));
        (void)take(clock.inspect(stop));
        require(chunk.bytes.size() <= chunk_bytes, limit);
        work.reserve<unsigned char>(chunk.bytes.size());
        require(chunk.name == anchor_name(slot, data.branch, key.generation) &&
                chunk.dtype == ChunkType::U64 && chunk.shape.size() == 1 &&
                chunk.bytes.size() % 8 == 0 &&
                chunk.shape[0] == static_cast<std::int64_t>(chunk.bytes.size() / 8));
        require(chunk.sha256 == checksum(chunk.bytes, work));
        const auto options = take(apply_static_policy(input.numerics(), limits.solver));
        Reader in{work, chunk.bytes};
        auto seed = decode(in, input, key, options);
        const auto flow =
            take(input.plate().input().conditions(key, data.window->step, limits.wake_intervals));
        const auto speeds = take(transport_criteria(input.numerics()));
        auto replay = j1::solve_free(input.plate().trial(), {input.plate().seed().id, seed.free},
                                     flow, seed.wake, speeds, options, stop, &clock);
        if (!replay && replay.error().resource &&
            replay.error().resource->kind == numeric::ResourceKind::Iterations)
            throw Failure(corrupt, "flutter.anchor.balance");
        auto eq = take(std::move(replay));
        require(eq.branch.history.size() == 1 &&
                eq.branch.history.front().force == seed.history.back().force);
        eq.branch.history = std::move(seed.history);
        std::optional<Regularity> proof;
        if (limits.flutter_rank)
            proof = verify_point(input, eq, options, *limits.flutter_rank, stop, clock);
        // Other branches may have advanced after this anchor was accepted.
        // Never restore their spent iterations to the available budget.
        const numeric::ExecutionRecord record{input.numerics().execution, {}};
        Parent restored(
            new Anchor(input, record, std::move(eq), std::move(seed.tangent), std::move(proof)));
        // Re-encode from the independently evaluated original equations.
        // A modified witness must not be accepted even after rehashing.
        work.reserve<unsigned char>(chunk.bytes.size());
        structure::shell::PlateBytes bytes;
        bytes.reserve(chunk.bytes.size());
        Writer out{work, chunk.bytes.size(), &bytes};
        encode(out, *restored, data.branch, seed.remaining);
        require(out.remaining < 8);
        bytes.resize(chunk.bytes.size(), 0);
        require(bytes == chunk.bytes);
        (void)take(clock.inspect(stop));
        return restored;
    });
}
} // namespace uvlas::io
