#include "aero/wake_history.hpp"

#include "aero/p1_interval.hpp"
#include "aero/p1_meter.hpp"

#include <boost/hash2/sha2.hpp>

#include <bit>
#include <cmath>
#include <map>

namespace uvlas::aero::detail {
namespace {
using U = std::uint64_t;
using numeric::Code;
using numeric::WordPair;
using Bytes = std::span<const unsigned char>;
using Hash = std::array<unsigned char, 32>;
constexpr U magic = 0x0131454b41575655ULL;
// Preserve the original wire format for empty starts. A prescribed
// initial sheet also owns its row offset and transport velocity.
constexpr U sheet_magic = 0x0231454b41575655ULL;
// A free sheet stores the interval offset and, only for the first step,
// the pre-step material velocities consumed by the trapezoid.
constexpr U free_magic = 0x0331454b41575655ULL;
constexpr auto incompatible = Code::CheckpointIncompatible;
constexpr auto stale = Code::StaleGeneration;
constexpr auto corrupt = Code::CheckpointCorrupt;
constexpr auto limit = Code::ResourceExceeded;
void check(bool ok, Code c = corrupt) {
    if (!ok)
        throw c;
}
template <class F>
auto guarded(const F& action) noexcept -> numeric::Result<decltype(action())> {
    try {
        return action();
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "wake.history"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(limit, "wake.history"));
    } catch (const std::length_error&) {
        return std::unexpected(numeric::Failure(limit, "wake.history"));
    } catch (...) {
        return std::unexpected(numeric::Failure(corrupt, "wake.history"));
    }
}
Hash digest(Bytes data, std::stop_token stop) {
    boost::hash2::sha2_256 hash;
    while (!data.empty()) {
        p1::check(stop);
        const auto part = data.first(std::min<std::size_t>(65536, data.size()));
        hash.update(part.data(), part.size());
        data = data.subspan(part.size());
    }
    Hash out{};
    std::ranges::copy(hash.result(), out.begin());
    return out;
}
// All fields are little endian u64 words. Doubles retain both words,
// including signed zero. The counting and comparison passes allocate nothing.
struct Writer {
    U remaining;
    std::stop_token stop;
    WakeBytes* output{};
    Bytes expected{};
    bool compare{};
    std::vector<U>* offsets{};
    U length{}, max_pairs{};
    void word(U x) {
        p1::check(stop);
        check(remaining >= 8, compare ? corrupt : limit);
        remaining -= 8;
        if (!output && !compare)
            return;
        for (unsigned i = 0; i < 8; ++i) {
            const auto b = static_cast<unsigned char>(x & 255U);
            if (compare) {
                check(!expected.empty() && expected.front() == b);
                expected = expected.subspan(1);
            } else
                output->push_back(b);
            x >>= 8;
        }
    }
    void sign(int x) {
        word(static_cast<U>(x));
    }
    void real(double x) {
        check(std::isfinite(x), Code::Nonfinite);
        word(std::bit_cast<U>(x));
    }
    void pair(WordPair x) {
        if (offsets) {
            check(offsets->size() < max_pairs, limit);
            offsets->push_back(length - remaining);
        }
        real(x.hi);
        real(x.lo);
    }
    void point(const Position& x) {
        for (auto v : x)
            pair(v);
    }
    void vector(const TransportVector& x) {
        for (auto v : x) {
            pair(v.center);
            real(v.radius);
            sign(v.exponent);
        }
    }
    void bound(const Topology& top) {
        const auto raw = top.input();
        word(raw.points.size());
        for (const auto& p : raw.points) {
            word(p.id.value);
            word(p.map.value);
            word(p.map_version);
            word(p.alias_of.has_value());
            if (p.alias_of)
                word(p.alias_of->value);
            point(p.reference);
            point(p.current);
        }
        word(raw.edges.size());
        for (const auto& e : raw.edges) {
            word(e.id.value);
            word(e.from.value);
            word(e.to.value);
            word(e.alias_of.has_value());
            if (e.alias_of)
                word(e.alias_of->value);
        }
        word(top.facets().size());
        for (const auto& f : top.facets()) {
            word(f.id.value);
            word(f.face.value);
            word(static_cast<U>(f.child));
            for (auto p : f.vertices)
                word(p.value);
            for (auto e : f.geometry) {
                word(e.id.value);
                sign(e.sign);
            }
        }
        word(top.trailing().size());
        for (const auto& te : top.trailing()) {
            word(te.wake_source.id.value);
            sign(te.wake_source.sign);
            word(te.bound_face.value);
            sign(te.transfer);
            for (auto owner : te.owners)
                word(static_cast<U>(owner));
        }
    }
};
struct Reader {
    Bytes data;
    std::stop_token stop;
    U word() {
        p1::check(stop);
        check(data.size() >= 8);
        U x = 0;
        for (unsigned i = 0; i < 8; ++i)
            x |= U(data[i]) << (8 * i);
        data = data.subspan(8);
        return x;
    }
    double real() {
        auto x = std::bit_cast<double>(word());
        check(std::isfinite(x));
        return x;
    }
    WordPair pair() {
        return {real(), real()};
    }
    Position point() {
        return {pair(), pair(), pair()};
    }
    TransportVector vector() {
        TransportVector v{};
        for (auto& x : v) {
            x.center = pair();
            x.radius = real();
            const auto power = std::bit_cast<std::int64_t>(word());
            // Only normalized exponents generated by p1::enclose. Check
            // before any signed exponent arithmetic or narrowing.
            check(power >= -1000000 && power <= 1000256 && x.radius >= 0);
            x.exponent = static_cast<int>(power);
        }
        return v;
    }
    void count(U n, U minimum) {
        check(word() == n && n <= data.size() / minimum);
    }
};
bool same(WordPair a, WordPair b) {
    return std::bit_cast<U>(a.hi) == std::bit_cast<U>(b.hi) &&
           std::bit_cast<U>(a.lo) == std::bit_cast<U>(b.lo);
}
void columns(Writer& out, std::span<const BoundStrength> values) {
    out.word(values.size());
    for (const auto& s : values) {
        out.word(s.face.value);
        out.pair(s.gamma);
    }
}
std::vector<BoundStrength> columns(Reader& in, const Topology& top, bool present) {
    const auto count = present ? top.input().faces.size() : 0;
    in.count(count, 24);
    std::vector<BoundStrength> result;
    result.reserve(count);
    std::map<FaceId, WordPair> seen;
    for (std::size_t i = 0; i < count; ++i) {
        BoundStrength x{{in.word()}, in.pair()};
        check(seen.emplace(x.face, x.gamma).second);
        result.push_back(x);
    }
    if (present)
        for (const auto& face : top.input().faces)
            check(seen.contains(face.id));
    return result;
}
} // namespace

struct WakeHistoryCodec {
    static void encode(Writer& out, const WakeGrowth& s, numeric::Generation generation) {
        check(!s.shifted_ && !s.steady_, incompatible);
        const auto& model = s.model_;
        out.word(s.free_intervals_ ? free_magic : s.sheet_ ? sheet_magic : magic);
        out.word(generation.value);
        out.word(model.id.value);
        out.word(model.input_revision);
        out.word(s.epoch_.value);
        out.word(static_cast<U>(model.transport));
        out.pair(model.step);
        out.pair(model.radius);
        out.point(s.wind_);
        if (s.sheet_) {
            out.word(s.sheet_->intervals);
            out.point(s.sheet_->velocity);
        }
        if (s.free_intervals_)
            out.word(s.free_intervals_);
        columns(out, s.gamma_);
        columns(out, s.prior_);
        out.word(s.bands_.size());
        for (const auto& x : s.bands_) {
            out.word(x.trailing.value);
            out.word(x.epoch.value);
            out.pair(x.mu);
        }
        out.word(s.rows_.size());
        for (const auto& x : s.rows_) {
            out.word(x.id.point.value);
            out.word(x.id.epoch.value);
            out.word(x.vertex.value);
            out.point(x.position);
            out.point(x.parent);
            out.word(static_cast<U>(x.stencil));
            if (x.previous)
                out.point(*x.previous);
        }
        out.word(s.birth_velocities_.size());
        for (const auto& v : s.birth_velocities_)
            out.vector(v);
        if (s.free_intervals_ && s.epoch_.value == 1) {
            out.word(s.initial_velocities_.size());
            for (const auto& v : s.initial_velocities_)
                out.vector(v);
        }
        // Re-evaluate these fields on restore, then compare, never assign.
        out.bound(s.bound_->topology());
        for (const auto& x : s.front_) {
            out.word(x.id.point.value);
            out.point(x.position);
            out.vector(x.velocity);
        }
        for (const auto& x : s.rows_) {
            out.vector(x.velocity);
            out.vector(x.residual);
        }
    }
    static WakeGrowth::Owner replay(WakeHistoryKey key, Contact::Owner bound, Bytes bytes,
                                    GrowthLimits limits, std::stop_token stop) {
        Reader in{bytes, stop};
        const auto& model = key.model;
        const auto epoch = key.epoch.value;
        const auto version = in.word();
        check(version == magic || version == sheet_magic || version == free_magic, incompatible);
        check(in.word() == key.generation.value && in.word() == model.id.value &&
                  in.word() == model.input_revision && in.word() == epoch,
              stale);
        check(in.word() == static_cast<U>(model.transport) && same(in.pair(), model.step) &&
                  same(in.pair(), model.radius),
              incompatible);
        const auto wind = in.point();
        std::optional<PrescribedSheet> sheet;
        if (version == sheet_magic) {
            check(model.transport == Transport::Prescribed, incompatible);
            sheet = PrescribedSheet{in.word(), in.point()};
            check(sheet->intervals > 0);
        }
        U free_intervals{};
        if (version == free_magic) {
            check(model.transport == Transport::Free, incompatible);
            free_intervals = in.word();
            check(free_intervals > 0);
        }
        const auto inherited = sheet ? sheet->intervals : free_intervals;
        const auto released = p1::checked_add(epoch, inherited);
        const auto& top = bound->topology();
        auto gamma = columns(in, top, true);
        auto prior = columns(in, top, epoch != 0);
        const U n = top.attached().size(), m = top.trailing().size();
        check(n && m, incompatible);
        const auto count = p1::checked_product(released, n);
        check(count <= limits.material_points, limit);
        const auto strips = p1::checked_product(released, m);
        in.count(p1::checked_add(strips, m), 32);
        std::vector<BandValue> bands;
        bands.reserve(strips);
        std::map<FaceId, WordPair> old;
        for (auto x : prior)
            old.emplace(x.face, x.gamma);
        for (U i = 0; i < strips + m; ++i) {
            const auto& edge = top.trailing()[i % m];
            check(in.word() == edge.wake_source.id.value && in.word() == i / m);
            auto mu = in.pair();
            if (i >= strips)
                continue; // signed current columns are regenerated below
            if (inherited && i / m && i / m <= inherited)
                check(same(bands[i % m].mu, mu));
            if (epoch && i / m == released - 1) {
                auto x = old.at(edge.bound_face);
                if (edge.transfer < 0)
                    x = {-x.hi, -x.lo};
                check(same(x, mu));
            }
            bands.push_back({edge.wake_source.id, {i / m}, mu, {}});
        }
        in.count(count, 128);
        std::vector<MaterialPosition> proposal;
        std::vector<TransportRow> previous;
        std::vector<FrontNode> front;
        proposal.reserve(count);
        if (epoch) {
            previous.reserve(count - n);
            front.reserve(n);
        }
        for (U i = 0; i < count; ++i) {
            Material id{{in.word()}, {in.word()}};
            check(id.point == top.attached()[i % n].point && id.epoch.value == i / n);
            (void)in.word(); // snapshot-local vertex is regenerated and checked
            proposal.push_back({id, in.point()});
            const auto parent = in.point();
            if (!epoch) {
                check(in.word() == static_cast<U>(Stencil::Initial));
            } else if (i / n + 1 == released) {
                check(in.word() == static_cast<U>(Stencil::Birth));
                front.push_back({{id.point}, parent, {}});
            } else {
                const bool restart = inherited && epoch == 1;
                check(in.word() == static_cast<U>(restart ? Stencil::Trapezoid : Stencil::Bdf2));
                TransportRow row{};
                row.id = id;
                row.position = parent;
                if (!restart)
                    row.parent = in.point();
                previous.push_back(row);
            }
        }
        in.count(front.size(), 96);
        for (auto& node : front)
            node.velocity = in.vector();
        if (free_intervals && epoch == 1) {
            in.count(previous.size(), 96);
            for (auto& row : previous)
                row.velocity = in.vector();
        }
        // The physical model is fixed; only the endpoint bound geometry is
        // used. The predecessor view contains exactly the consumed stencil.
        const WakeGrowth::Prior history{
            {epoch ? epoch - 1 : 0}, bound, front, previous, bands, prior, true};
        auto rebuilt =
            WakeGrowth::evaluate(epoch ? &history : nullptr, model,
                                 {bound, gamma, wind, key.epoch, model.id, model.input_revision},
                                 proposal, limits, stop, sheet, {}, free_intervals);
        if (!rebuilt) {
            const auto code = rebuilt.error().code;
            throw code == limit || code == Code::Cancelled || code == Code::Unsupported ? code
                                                                                        : corrupt;
        }
        check((*rebuilt)->transport_converged());
        Writer verifier{bytes.size(), stop, nullptr, bytes, true};
        encode(verifier, **rebuilt, key.generation);
        check(verifier.remaining == 0);
        return std::move(*rebuilt);
    }
};
numeric::Result<std::vector<U>> wake_pair_offsets(const WakeGrowth& state,
                                                  numeric::Generation generation, Bytes input,
                                                  U max_pairs, std::stop_token stop) noexcept {
    return guarded([&] {
        p1::check(stop);
        check(input.size() >= 32);
        const auto bytes = input.first(input.size() - 32);
        check(std::ranges::equal(digest(bytes, stop), input.last(32)));
        std::vector<U> offsets;
        offsets.reserve(std::min<U>(bytes.size() / 16, max_pairs));
        Writer verifier{bytes.size(), stop,     nullptr,      bytes,
                        true,         &offsets, bytes.size(), max_pairs};
        WakeHistoryCodec::encode(verifier, state, generation);
        check(verifier.remaining == 0);
        return offsets;
    });
}
numeric::Result<WakeBytes> save_wake_history(const WakeGrowth& s, numeric::Generation generation,
                                             WakeHistoryLimits limits,
                                             std::stop_token stop) noexcept {
    return guarded([&] {
        p1::check(stop);
        check(s.transport_converged(), Code::NonlinearUnconverged);
        WakeBytes result;
        const U capacity = std::min<U>(limits.bytes, result.max_size());
        check(capacity >= 32 && s.rows().size() <= limits.growth.material_points, limit);
        Writer plan{capacity - 32, stop};
        WakeHistoryCodec::encode(plan, s, generation);
        const auto length = capacity - plan.remaining;
        result.reserve(length);
        Writer out{length - 32, stop, &result};
        WakeHistoryCodec::encode(out, s, generation);
        check(!out.remaining);
        const auto hash = digest(result, stop);
        result.insert(result.end(), hash.begin(), hash.end());
        p1::check(stop);
        return result;
    });
}
numeric::Result<WakeGrowth::Owner> restore_wake_history(WakeHistoryKey key, Contact::Owner bound,
                                                        Bytes input, WakeHistoryLimits limits,
                                                        std::stop_token stop) noexcept {
    return guarded([&] {
        p1::check(stop);
        check(bool(bound), Code::InvalidInput);
        check(input.size() <= limits.bytes, limit);
        check(input.size() >= 32);
        auto payload = input.first(input.size() - 32);
        check(std::ranges::equal(digest(payload, stop), input.last(32)));
        return WakeHistoryCodec::replay(key, std::move(bound), payload, limits.growth, stop);
    });
}
} // namespace uvlas::aero::detail
