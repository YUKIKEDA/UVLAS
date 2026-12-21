#include "structure/pg_history.hpp"

#include "structure/pg_chart_detail.hpp"

#include <string>

namespace uvlas::structure::shell {
namespace {
using namespace chart_detail;
using Bytes = std::span<const unsigned char>;
using Z = boost::multiprecision::cpp_int;
constexpr std::array<unsigned char, 8> tag{'P', 'G', '-', 'B', 'D', 'F', '2', 1};
constexpr auto corrupt = Code::CheckpointCorrupt;
constexpr auto incompatible = Code::CheckpointIncompatible;
constexpr auto limit = Code::ResourceExceeded;

void require(bool ok, Code code = corrupt) {
    if (!ok)
        throw code;
}
template <class F>
auto run(const F& call) noexcept -> numeric::Result<decltype(call())> {
    try {
        return call();
    } catch (const Failure& f) {
        return std::unexpected(f);
    } catch (Code c) {
        return std::unexpected(Failure(c, "pg.history"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(limit, "pg.history"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(limit, "pg.history"));
    } catch (...) {
        return std::unexpected(Failure(Code::InvalidInput, "pg.history"));
    }
}
template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}

PgTraceId checksum(Bytes bytes, Work& work) {
    boost::hash2::sha2_256 hash;
    while (!bytes.empty()) {
        const auto part = bytes.first(std::min<std::size_t>(bytes.size(), 65536));
        work.charge(part.size());
        hash.update(part.data(), part.size());
        bytes = bytes.subspan(part.size());
    }
    PgTraceId result{};
    std::ranges::copy(hash.result(), result.begin());
    return result;
}

// Internal v1. All words and frame lengths are little endian u64. Rationals
// are reduced signed numerator and positive denominator in decimal ASCII.
struct Writer {
    Work& work;
    Size remaining;
    PlateBytes* dst;
    void raw(Bytes value) {
        require(value.size() <= remaining, limit);
        remaining -= value.size();
        work.charge(value.size());
        if (dst)
            dst->insert(dst->end(), value.begin(), value.end());
    }
    void word(Size v) {
        std::array<unsigned char, 8> b{};
        for (auto& x : b) {
            x = static_cast<unsigned char>(v & 255U);
            v >>= 8;
        }
        raw(b);
    }
    void integer(const std::string& s) {
        word(s.size());
        raw({reinterpret_cast<const unsigned char*>(s.data()), s.size()});
    }
    void scalar(const Q& x) {
        work.check(x);
        integer(numerator(x).str());
        integer(denominator(x).str());
    }
    void values(const PgValues& x) {
        for (const auto& v : x)
            for (const auto& q : v)
                scalar(q);
    }
};

struct Reader {
    Work& work;
    Bytes bytes;
    Bytes raw(Size n) {
        require(n <= bytes.size());
        work.charge(n);
        auto part = bytes.first(n);
        bytes = bytes.subspan(n);
        return part;
    }
    Size word() {
        auto s = raw(8);
        Size v = 0;
        for (auto i = s.size(); i > 0; --i)
            v = (v << 8) | s[i - 1];
        return v;
    }
    Z integer() {
        auto digits = raw(word());
        require(!digits.empty());
        const bool negative = digits.front() == '-';
        if (negative)
            digits = digits.subspan(1);
        require(!digits.empty() && (digits.front() != '0' || (!negative && digits.size() == 1)));
        require(digits.size() <= work.cap.integer_bits, limit);
        Z x = 0;
        for (auto c : digits) {
            require(c >= '0' && c <= '9');
            work.charge(x == 0 ? 1 : 1 + boost::multiprecision::msb(x) / 64);
            x *= 10;
            x += c - '0';
            require(x == 0 || boost::multiprecision::msb(x) < work.cap.integer_bits, limit);
        }
        return negative ? -x : x;
    }
    Q scalar() {
        const Z a = integer(), b = integer();
        require(b > 0);
        const Q x(a, b);
        require(numerator(x) == a && denominator(x) == b);
        return x;
    }
    PgValues values(Size n) {
        storage<PgTriple>(work, n, 3);
        PgValues result(n);
        for (auto& v : result)
            for (auto& x : v)
                x = scalar();
        return result;
    }
    void verify(const PgValues& values) {
        for (const auto& v : values)
            for (const auto& x : v)
                require(scalar() == x);
    }
};

struct Expanded {
    PgValues q, u;
};
struct Context {
    const DynamicPlate& model;
    const PlateHistoryKey& key;
    Work& work;
    PgTraceLimits chart_limits;
    const PgSparseChart& chart;
    Size n, free;
    Code error;
    Context(const DynamicPlate& plate, const PlateHistoryKey& expected, Work& w,
            PgTraceLimits limits, Code mismatch)
        : model(plate),
          key(expected),
          work(w),
          chart_limits(limits),
          chart(plate.trial.chart),
          n(chart.equations().data().columns),
          free(chart.data().free_columns.size()),
          error(mismatch) {
        work.check(model.step);
        work.check(model.density);
        work.check(key.time);
        require(model.step > 0 && model.density > 0 && n > 0 && free <= n &&
                    key.phase <= PlatePhase::Regular,
                Code::InvalidInput);
        require(n <= work.cap.rows, limit);
    }
    Size count() const {
        return key.phase == PlatePhase::Start ? 2 : 3;
    }
    Expanded expand(const PlateHistory& h, Size index) const {
        require(h.id == chart.data().id, Code::StaleGeneration);
        const bool taylor = key.phase != PlatePhase::Regular && index + 1 == count();
        work.check(h.time);
        require(h.time == key.time - index * model.step &&
                    h.origin == (taylor ? PlateOrigin::Taylor : PlateOrigin::Physical),
                error);
        require(h.position.size() == free && h.velocity.size() == n, error);
        validate({h.id, h.position}, h.id, free, work);
        validate({h.id, h.velocity}, h.id, n, work);
        storage<PgTriple>(work, free, 3);
        PgValues u;
        u.reserve(free);
        for (auto i : chart.data().free_columns)
            u.push_back(h.velocity.at(i));
        require(take(chart.tangent({h.id, u}, chart_limits, work.stop)) == h.velocity, error);
        storage<PgTriple>(work, n, 3);
        return {take(chart.position({h.id, h.position}, chart_limits, work.stop)), std::move(u)};
    }
    void derivatives(const PlateHistory& current, const PlateHistory& prior,
                     const PlateHistory* earlier, const PgValues& acceleration,
                     const PgValues& defect) const {
        require(acceleration.size() == n && (earlier ? defect.size() == free : defect.empty()),
                error);
        validate({current.id, acceleration}, current.id, n, work);
        const auto& columns = chart.data().free_columns;
        if (key.phase != PlatePhase::Regular) {
            const auto& initial = earlier ? prior : current;
            const auto& aux = earlier ? *earlier : prior;
            for (Size i = 0; i < free; ++i) {
                auto expected = initial.position[i];
                add(expected, initial.velocity[columns[i]], -model.step, work);
                require(aux.position[i] == expected, error);
            }
        }
        if (!earlier) {
            for (Size i = 0; i < n; ++i) {
                auto expected = current.velocity[i];
                add(expected, acceleration[i], -model.step, work);
                require(prior.velocity[i] == expected, error);
            }
            return;
        }
        // Same order as plate_bdf2: present, parent, earlier, then -u.
        const Q c = 1 / (2 * model.step);
        const auto derivative = [&](const PgTriple& x, const PgTriple& y, const PgTriple& z) {
            PgTriple r{};
            add(r, x, 3 * c, work);
            add(r, y, -4 * c, work);
            add(r, z, c, work);
            return r;
        };
        for (Size i = 0; i < n; ++i)
            require(acceleration[i] ==
                        derivative(current.velocity[i], prior.velocity[i], earlier->velocity[i]),
                    error);
        for (Size i = 0; i < free; ++i) {
            auto r = derivative(current.position[i], prior.position[i], earlier->position[i]);
            add(r, current.velocity[columns[i]], -1, work);
            require(r == defect[i], error);
        }
    }
};
PlateBytes save(const DynamicPlate& p, const PlateHistoryKey& key, const PlateHistory& current,
                const PlateHistory& prior, const PlateHistory* earlier, const PgValues& position,
                const PgValues& acceleration, const PgValues& defect, HistoryLimits limits,
                const std::stop_token& stop) {
    Work work{limits.storage, stop};
    Context ctx(p, key, work, limits.chart, Code::InvalidInput);
    require((earlier != nullptr) == (ctx.count() == 3), Code::InvalidInput);
    const std::array samples{&current, &prior, earlier};
    std::array<Expanded, 3> expanded;
    for (Size i = 0; i < ctx.count(); ++i)
        expanded[i] = ctx.expand(*samples[i], i);
    require(position == expanded[0].q, Code::InvalidInput);
    ctx.derivatives(current, prior, earlier, acceleration, defect);
    const auto emit = [&](Writer& writer) {
        writer.raw(tag);
        writer.word(key.epoch.value);
        writer.word(static_cast<Size>(key.phase));
        writer.word(p.trial.patch.physical);
        writer.raw(ctx.chart.data().id);
        writer.word(ctx.free);
        writer.word(ctx.n);
        writer.scalar(p.step);
        writer.scalar(p.density);
        for (Size i = 0; i < ctx.count(); ++i) {
            const auto& h = *samples[i];
            writer.word(h.origin == PlateOrigin::Taylor ? 1 : 0);
            writer.scalar(h.time);
            writer.values(h.position);
            writer.values(h.velocity);
            writer.values(expanded[i].q);
            writer.values(expanded[i].u);
        }
        writer.values(defect);
        writer.values(acceleration);
    };
    PlateBytes result;
    const auto capacity = std::min<Size>(limits.payload_bytes, result.max_size());
    constexpr auto trailer = PgTraceId{}.size();
    require(capacity >= trailer, limit);
    Writer plan{work, capacity - trailer, nullptr};
    emit(plan);
    const auto size = capacity - plan.remaining;
    work.reserve<unsigned char>(size);
    result.reserve(size);
    Writer out{work, size, &result};
    emit(out);
    out.raw(checksum(result, work));
    require(out.remaining == 0, Code::InvalidInput);
    return result;
}
} // namespace

numeric::Result<PlateBytes> save_plate_history(const DynamicPlate& p, const PlateHistoryKey& key,
                                               const PlateStart& state, HistoryLimits limits,
                                               const std::stop_token& stop) noexcept {
    return run([&] {
        return save(p, key, state.initial, state.auxiliary, nullptr, state.position,
                    state.balance.acceleration, {}, limits, stop);
    });
}
numeric::Result<PlateBytes> save_plate_history(const DynamicPlate& p, const PlateHistoryKey& key,
                                               const DynamicAction& state, PlateStencil history,
                                               HistoryLimits limits,
                                               const std::stop_token& stop) noexcept {
    return run([&] {
        return save(p, key, state.endpoint, history.parent, &history.earlier, state.position,
                    state.balance.acceleration, state.kinematic, limits, stop);
    });
}

numeric::Result<PlateRestart> restore_plate_history(const DynamicPlate& p,
                                                    const PlateHistoryKey& key, Bytes input,
                                                    HistoryLimits limits,
                                                    const std::stop_token& stop) noexcept {
    return run([&] {
        Work work{limits.storage, stop};
        Context ctx(p, key, work, limits.chart, corrupt);
        require(input.size() <= limits.payload_bytes, limit);
        constexpr auto trailer = PgTraceId{}.size();
        require(input.size() >= trailer);
        const auto payload = input.first(input.size() - trailer);
        require(std::ranges::equal(checksum(payload, work), input.last(trailer)));
        Reader in{work, payload};
        require(std::ranges::equal(in.raw(tag.size()), tag), incompatible);
        require(in.word() == key.epoch.value, Code::StaleGeneration);
        require(in.word() == static_cast<Size>(key.phase) && in.word() == p.trial.patch.physical,
                incompatible);
        require(std::ranges::equal(in.raw(ctx.chart.data().id.size()), ctx.chart.data().id),
                incompatible);
        require(in.word() == ctx.free && in.word() == ctx.n);
        require(in.scalar() == p.step && in.scalar() == p.density, incompatible);
        const auto sample = [&](Size i) {
            auto origin = in.word();
            require(origin <= 1);
            PlateHistory h{ctx.chart.data().id, in.scalar(), in.values(ctx.free), in.values(ctx.n),
                           origin ? PlateOrigin::Taylor : PlateOrigin::Physical};
            auto expanded = ctx.expand(h, i);
            in.verify(expanded.q);
            in.verify(expanded.u);
            return h;
        };
        PlateRestart restored{sample(0), sample(1), {}, {}, {}};
        if (ctx.count() == 3) {
            restored.witness = sample(2);
            restored.kinematic = in.values(ctx.free);
        }
        restored.acceleration = in.values(ctx.n);
        require(in.bytes.empty());
        ctx.derivatives(restored.current, restored.previous,
                        restored.witness ? &*restored.witness : nullptr, restored.acceleration,
                        restored.kinematic);
        work.charge();
        return restored;
    });
}
} // namespace uvlas::structure::shell
