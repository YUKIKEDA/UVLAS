#include "coupled/initial_history.hpp"

#include "coupled/material_history.hpp"
#include "structure/pg_chart_detail.hpp"

#include <bit>
#include <cmath>
#include <limits>

namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::shell;
using namespace structure::chart_detail;
using numeric::Code;
using numeric::Failure;
using Bytes = std::span<const unsigned char>;
using Z = boost::multiprecision::cpp_int;
constexpr std::array<unsigned char, 8> tag{'J', '1', '-', 'I', 'N', 'I', 'T', 1};
constexpr std::array<unsigned char, 8> material_tag{'J', '1', '-', 'M', 'A', 'T', 'L', 1};
constexpr std::array<unsigned char, 8> free_tag{'J', '1', '-', 'F', 'R', 'E', 'E', 1};
constexpr auto corrupt = Code::CheckpointCorrupt, limit = Code::ResourceExceeded;
void require(bool ok, Code c = corrupt) {
    if (!ok)
        throw Failure(c, "j1.initial_history");
}
template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
PlateHistoryKey start_key() {
    return {{0}, 0, PlatePhase::Start};
}
// The two child codecs already bind chart, density, step, revision,
// transport and core radius. Include the other model fields even when
// zero loads would make them unobservable from initial data alone.
PgTraceId model_id(const TransientModel& model, Work& work, const MaterialReplay* source) {
    Identity id{work, {}};
    if (source) {
        auto origin = take(material_identity(*source, work.cap, work.stop));
        id.hash.update(origin.data(), origin.size());
    }
    const auto& k = model.grid.key;
    id.word(k.model);
    id.word(k.generation);
    id.word(k.patch);
    id.word(k.basis);
    id.word(k.trial);
    id.word(model.grid.chordwise);
    id.word(model.grid.spanwise);
    id.word(std::bit_cast<Size>(model.air_density));
    const auto& m = model.plate.trial.material;
    for (const auto* x : {&m.young, &m.poisson}) {
        require(isfinite(*x), Code::Nonfinite);
        int exponent = 0;
        const auto fraction = frexp(*x, &exponent);
        id.word(static_cast<Size>(exponent));
        id.rational(Q(fraction));
    }
    return digest(id);
}
PgTraceId checksum(Bytes bytes, Work& work) {
    Identity id{work, {}};
    while (!bytes.empty()) {
        const auto part = bytes.first(std::min<std::size_t>(65536, bytes.size()));
        work.charge(part.size());
        id.hash.update(part.data(), part.size());
        bytes = bytes.subspan(part.size());
    }
    return digest(id);
}
// Little endian words. Cartesian load rationals are canonical, using
// minimal big-endian magnitudes, one sign word and two sized integers.
// The pinned Boost export loop compares a signed int bit count. Bound
// both directions before the library narrows any length.
constexpr Size max_magnitude = std::numeric_limits<int>::max() / 8;
struct Writer {
    Work& work;
    Size left;
    InitialHistory* out;
    void consume(Size n) {
        require(n <= left, limit);
        left -= n;
        work.charge(n);
    }
    void raw(Bytes bytes) {
        consume(bytes.size());
        if (out)
            out->insert(out->end(), bytes.begin(), bytes.end());
    }
    void word(Size x) {
        std::array<unsigned char, 8> b{};
        for (auto& v : b) {
            v = static_cast<unsigned char>(x & 255);
            x >>= 8;
        }
        raw(b);
    }
    void pair(numeric::WordPair value) {
        require(std::isfinite(value.hi) && std::isfinite(value.lo), Code::Nonfinite);
        word(std::bit_cast<Size>(value.hi));
        word(std::bit_cast<Size>(value.lo));
    }
    void magnitude(const Z& x) {
        const Size n = x == 0 ? 0 : 1 + boost::multiprecision::msb(x) / 8;
        require(n <= max_magnitude, limit);
        word(n);
        consume(n);
        if (n && out)
            export_bits(x, std::back_inserter(*out), 8, true);
    }
    void rational(const Q& x) {
        work.check(x);
        word(x < 0 ? 1 : 0);
        magnitude(abs(numerator(x)));
        magnitude(denominator(x));
    }
};
struct Reader {
    Work& work;
    Bytes data;
    Bytes raw(Size n) {
        require(n <= data.size());
        work.charge(n);
        const auto part = data.first(n);
        data = data.subspan(n);
        return part;
    }
    Size word() {
        const auto part = raw(8);
        Size x = 0;
        for (auto i = part.size(); i > 0; --i)
            x = (x << 8) | part[i - 1];
        return x;
    }
    numeric::WordPair pair() {
        numeric::WordPair x{std::bit_cast<double>(word()), std::bit_cast<double>(word())};
        require(std::isfinite(x.hi) && std::isfinite(x.lo));
        return x;
    }
    Z magnitude() {
        const auto n = word();
        if (!n)
            return 0;
        require(n <= max_magnitude && work.cap.integer_bits > 0 &&
                    n - 1 <= (work.cap.integer_bits - 1) / 8,
                limit);
        const auto bytes = raw(n);
        require(bytes.front() != 0);
        Z x = 0;
        import_bits(x, bytes.begin(), bytes.end(), 8, true);
        require(boost::multiprecision::msb(x) < work.cap.integer_bits, limit);
        return x;
    }
    Q rational() {
        const auto sign = word();
        require(sign <= 1);
        auto a = magnitude();
        const auto b = magnitude();
        require(b > 0 && (!sign || a != 0));
        if (sign)
            a = -a;
        const Q x(a, b);
        require(numerator(x) == a && denominator(x) == b);
        return x;
    }
};
bool same(const PlateHistory& a, const PlateHistory& b) {
    return a.id == b.id && a.origin == b.origin && a.time == b.time && a.position == b.position &&
           a.velocity == b.velocity;
}
bool same(numeric::WordPair a, numeric::WordPair b) {
    return std::bit_cast<Size>(a.hi) == std::bit_cast<Size>(b.hi) &&
           std::bit_cast<Size>(a.lo) == std::bit_cast<Size>(b.lo);
}
template <class State>
State replay(const TransientModel& model, Bytes record, const InitialLimits& limits,
             InitialHistoryLimits caps, Work& work, const InitialForcing* expected_start,
             const MaterialReplay* source) {
    work.charge();
    require(record.size() <= caps.bytes, limit);
    constexpr Size trailer = PgTraceId{}.size();
    require(record.size() >= trailer);
    Reader in{work, record.first(record.size() - trailer)};
    require(std::ranges::equal(checksum(in.data, work), record.last(trailer)));
    require(std::ranges::equal(in.raw(tag.size()), source ? material_tag : tag),
            Code::CheckpointIncompatible);
    require(std::ranges::equal(in.raw(trailer), model_id(model, work, source)),
            Code::StaleGeneration);
    const auto plate = in.raw(in.word());
    const auto wake = in.raw(in.word());
    require(plate.size() <= caps.blocks.plate.payload_bytes &&
                wake.size() <= caps.blocks.wake_bytes,
            limit);
    const auto count = static_cast<Size>(model.grid.chordwise) * model.grid.spanwise;
    require(count <= limits.transient.flow.max_panels, limit);
    require(in.word() == count && count <= in.data.size() / 24);
    Reader rates{work, in.raw(count * 24)};
    aero::Position wind{}, wind_rate{};
    for (auto* x : {&wind, &wind_rate})
        for (auto& v : *x)
            v = in.pair();
    const auto& chart = model.plate.trial.chart;
    const auto n = chart.equations().data().columns;
    require(in.word() == n && n <= in.data.size() / 75);
    storage<PgTriple>(work, n, 3);
    PgValues load(n);
    for (auto& p : load)
        for (auto& x : p)
            x = in.rational();
    require(in.data.empty());
    const auto saved =
        take(restore_plate_history(model.plate, start_key(), plate, caps.blocks.plate, work.stop));
    const auto& free = chart.data().free_columns;
    storage<PgTriple>(work, free.size(), 3);
    PgValues velocity;
    velocity.reserve(free.size());
    for (auto j : free) {
        work.charge();
        velocity.push_back(saved.current.velocity.at(j));
    }
    const auto id = saved.current.id;
    const InitialForcing input{
        {{id, saved.current.position}, {id, velocity}, {id, load}}, wind, wind_rate};
    if (expected_start) {
        const auto& requested = *expected_start;
        auto compare = [&](PgChartInput a, PgChartInput b) {
            require(a.id == b.id && a.values.size() == b.values.size(),
                    Code::CheckpointIncompatible);
            for (Size i = 0; i < a.values.size(); ++i) {
                work.charge();
                require(a.values[i] == b.values[i], Code::CheckpointIncompatible);
            }
        };
        compare(input.structure.position, requested.structure.position);
        compare(input.structure.velocity, requested.structure.velocity);
        compare(input.structure.load, requested.structure.load);
        for (unsigned i = 0; i < 3; ++i)
            require(same(input.wind[i], requested.wind[i]) &&
                        same(input.wind_rate[i], requested.wind_rate[i]),
                    Code::CheckpointIncompatible);
    }
    auto fresh = [&] {
        if constexpr (std::is_same_v<State, MaterialStart>) {
            const auto& eq = source->branch();
            for (unsigned i = 0; i < 3; ++i)
                require(same(input.wind[i], eq.conditions.wind[i]), Code::CheckpointIncompatible);
            if (const auto* free_state = std::get_if<FreeEquilibrium>(&source->equilibrium)) {
                require(model.growth.transport == aero::detail::Transport::Free,
                        Code::CheckpointIncompatible);
                return take(initialize_free_material(
                    model, *free_state, source->fields, source->points, input.structure.load,
                    input.wind_rate, source->steady, limits, work.stop));
            }
            require(model.growth.transport == aero::detail::Transport::Prescribed,
                    Code::CheckpointIncompatible);
            return take(initialize_material(model, std::get<Equilibrium>(source->equilibrium),
                                            source->fields, source->points, input.structure.load,
                                            input.wind_rate, source->steady, limits, work.stop));
        } else
            return take(initialize_empty(model, input, limits, work.stop));
    }();
    require(same(saved.current, fresh.plate.initial) &&
            same(saved.previous, fresh.plate.auxiliary) &&
            saved.acceleration == fresh.plate.balance.acceleration);
    const auto& parent = *fresh.parent;
    require(parent.initial().size() == count);
    for (const auto& rate : parent.initial())
        require(rates.word() == rate.face.value && same(rates.pair(), rate.rate));
    // Recreate the entire wake record, including the signed TE
    // columns, bound ownership and attached fluid velocity enclosures.
    const auto built = take(aero::detail::save_wake_history(
        *parent.wake(), {model.grid.key.generation},
        {caps.blocks.wake_bytes, limits.transient.flow.growth}, work.stop));
    require(std::ranges::equal(wake, built));
    work.charge();
    return fresh;
}
} // namespace
numeric::Result<InitialSolution>
restore_initial_history(const TransientModel& model, Bytes record, const InitialLimits& limits,
                        InitialHistoryLimits caps, const std::stop_token& stop,
                        const InitialForcing* expected_start) noexcept {
    return attempt([&] {
        Work work{limits.work, stop};
        return replay<InitialSolution>(model, record, limits, caps, work, expected_start, nullptr);
    });
}
namespace {
template <class State>
numeric::Result<InitialHistory>
save_history(const TransientModel& model, const InitialForcing& forcing, const State& state,
             const MaterialReplay* source, const InitialLimits& limits, InitialHistoryLimits caps,
             const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.work, stop};
        work.charge();
        require(state.parent && state.parent->matches_model(model) &&
                    state.parent->grid().key == model.grid.key,
                Code::StaleGeneration);
        const auto& parent = *state.parent;
        require(!parent.wake()->epoch().value && same(parent.current(), state.plate.initial) &&
                    same(parent.earlier(), state.plate.auxiliary),
                Code::InvalidInput);
        const auto& chart = model.plate.trial.chart;
        const auto& free = chart.data().free_columns;
        const auto id = chart.data().id;
        const auto& s = forcing.structure;
        validate(s.load, id, chart.equations().data().columns, work);
        validate(s.position, id, free.size(), work);
        validate(s.velocity, id, free.size(), work);
        for (Size i = 0; i < free.size(); ++i)
            require(parent.current().position.at(i) == s.position.values[i] &&
                        parent.current().velocity.at(free[i]) == s.velocity.values[i],
                    Code::InvalidInput);
        caps.blocks.plate.payload_bytes = std::min(caps.blocks.plate.payload_bytes, caps.bytes);
        caps.blocks.wake_bytes = std::min(caps.blocks.wake_bytes, caps.bytes);
        const auto plate = take(
            save_plate_history(model.plate, start_key(), state.plate, caps.blocks.plate, stop));
        const auto wake = take(aero::detail::save_wake_history(
            *parent.wake(), {model.grid.key.generation},
            {caps.blocks.wake_bytes, limits.transient.flow.growth}, stop));
        const auto model_tag = model_id(model, work, source);
        const auto emit = [&](Writer& out) {
            out.raw(source ? material_tag : tag);
            out.raw(model_tag);
            for (const auto* part : {&plate, &wake}) {
                out.word(part->size());
                out.raw(*part);
            }
            out.word(parent.initial().size());
            for (const auto& rate : parent.initial()) {
                out.word(rate.face.value);
                out.pair(rate.rate);
            }
            for (const auto* x : {&forcing.wind, &forcing.wind_rate})
                for (const auto& v : *x)
                    out.pair(v);
            out.word(s.load.values.size());
            for (const auto& p : s.load.values)
                for (const auto& q : p)
                    out.rational(q);
        };
        InitialHistory result;
        const Size capacity = std::min<Size>(caps.bytes, result.max_size());
        Writer plan{work, capacity, nullptr};
        emit(plan);
        plan.consume(PgTraceId{}.size());
        const auto size = capacity - plan.left;
        work.reserve<unsigned char>(size);
        result.reserve(size);
        Writer out{work, size, &result};
        emit(out);
        out.raw(checksum(result, work));
        require(!out.left, Code::InvalidInput);
        // Public InitialSolution fields can be mixed with another trial.
        // Seal only records whose forcing reproduces the supplied solution.
        Work validation{limits.work, stop};
        const auto check = replay<State>(model, result, limits, caps, validation, &forcing, source);
        if constexpr (std::is_same_v<State, MaterialStart>) {
            require(state.speed_conversion == check.speed_conversion &&
                        state.circulatory_radius == check.circulatory_radius &&
                        state.frozen.size() == check.frozen.size() &&
                        state.detached.size() == check.detached.size() &&
                        state.rates.size() == check.rates.size(),
                    Code::InvalidInput);
            auto same_resultant = [](const auto& a, const auto& b) {
                for (unsigned k = 0; k < 3; ++k)
                    require(same(a[k].center, b[k].center) && a[k].radius == b[k].radius &&
                                a[k].exponent == b[k].exponent,
                            Code::InvalidInput);
            };
            same_resultant(state.circulatory_force, check.circulatory_force);
            same_resultant(state.circulatory_moment, check.circulatory_moment);
            for (Size i = 0; i < state.rates.size(); ++i) {
                work.charge();
                require(state.rates[i].face == check.rates[i].face &&
                            same(state.rates[i].rate, check.rates[i].rate),
                        Code::InvalidInput);
            }
            for (Size i = 0; i < state.frozen.size(); ++i) {
                work.charge();
                const auto& x = state.frozen[i];
                const auto& y = check.frozen[i];
                require(x.trailing == y.trailing && x.epoch == y.epoch &&
                            same(x.strength, y.strength),
                        Code::InvalidInput);
            }
            for (Size i = 0; i < state.detached.size(); ++i) {
                work.charge();
                const auto& x = state.detached[i];
                const auto& y = check.detached[i];
                require(x.id == y.id, Code::InvalidInput);
                for (unsigned k = 0; k < 3; ++k)
                    require(same(x.position[k], y.position[k]), Code::InvalidInput);
            }
        }
        const auto& a = state.plate.balance;
        const auto& b = check.plate.balance;
        require(state.total_force == check.total_force &&
                    state.flow_residual == check.flow_residual &&
                    state.flow_radius == check.flow_radius && a.inertia == b.inertia &&
                    a.original == b.original && a.support == b.support &&
                    a.dual.free_force == b.dual.free_force && a.dual.lambda == b.dual.lambda,
                Code::InvalidInput);
        work.charge();
        return result;
    });
}
} // namespace
numeric::Result<InitialHistory>
save_initial_history(const TransientModel& model, const InitialForcing& forcing,
                     const InitialSolution& state, const InitialLimits& limits,
                     InitialHistoryLimits caps, const std::stop_token& stop) noexcept {
    return save_history(model, forcing, state, nullptr, limits, caps, stop);
}
numeric::Result<InitialHistory>
save_material_history(const TransientModel& model, const InitialForcing& forcing,
                      const MaterialStart& state, const MaterialReplay& source,
                      const InitialLimits& limits, InitialHistoryLimits caps,
                      const std::stop_token& stop) noexcept {
    return save_history(model, forcing, state, &source, limits, caps, stop);
}
numeric::Result<MaterialStart>
restore_material_history(const TransientModel& model, Bytes record, const MaterialReplay& source,
                         const InitialLimits& limits, InitialHistoryLimits caps,
                         const std::stop_token& stop,
                         const InitialForcing* expected_start) noexcept {
    return attempt([&] {
        Work work{limits.work, stop};
        return replay<MaterialStart>(model, record, limits, caps, work, expected_start, &source);
    });
}
numeric::Result<PgTraceId> material_identity(const MaterialReplay& source, PgTraceLimits limits,
                                             const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits, stop};
        Identity id{work, {}};
        const auto& eq = source.branch();
        const auto& c = eq.conditions;
        const auto& wing = eq.solution.wing;
        require(wing.geometry != nullptr, Code::InvalidInput);
        const auto* free_state = std::get_if<FreeEquilibrium>(&source.equilibrium);
        const auto& kind = free_state ? free_tag : material_tag;
        id.hash.update(kind.data(), kind.size());
        id.word(c.intervals);
        id.word(c.key.trial);
        id.rational(c.step);
        id.rational(eq.nonpenetration_scale);
        auto point = [&](const aero::Position& x) {
            for (const auto& v : x) {
                id.word(std::bit_cast<Size>(v.hi));
                id.word(std::bit_cast<Size>(v.lo));
            }
        };
        if (free_state) {
            id.word(free_state->wake.size());
            for (const auto& row : free_state->wake) {
                id.word(row.id.value);
                point(row.current);
            }
        }
        point(c.wind);
        point(c.origin);
        auto triple = [&](const PgTriple& x) {
            for (const auto& v : x)
                id.rational(v);
        };
        triple(c.transport);
        auto rows = [&](const PgValues& v) {
            id.word(v.size());
            for (const auto& x : v)
                triple(x);
        };
        rows(eq.free);
        const auto nodes = wing.geometry->topology().input().points;
        id.word(nodes.size());
        for (const auto& node : nodes) {
            id.word(node.id.value);
            point(node.current);
        }
        id.word(wing.rows.size());
        for (const auto& row : wing.rows) {
            id.word(row.station.face.value);
            id.word(std::bit_cast<Size>(row.circulation));
        }
        id.word(source.fields.size());
        for (const auto& field : source.fields) {
            id.word(field.physical);
            id.hash.update(field.basis.data(), field.basis.size());
            rows(field.field.displacement);
            rows(field.field.velocity);
        }
        id.word(source.points.size());
        for (const auto& test : source.points) {
            id.word(test.physical);
            id.word(static_cast<Size>(test.quantity));
            id.word(static_cast<Size>(test.side_s));
            id.word(static_cast<Size>(test.side_t));
            triple(test.coordinates);
            triple(test.value);
            triple(test.tolerance);
        }
        return digest(id);
    });
}
} // namespace uvlas::coupled::j1
