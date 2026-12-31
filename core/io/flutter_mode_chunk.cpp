#include "io/flutter_mode_chunk.hpp"

#include "aero/p1_exponent.hpp"
#include "coupled/static_rank.hpp"
#include "io/flutter_accuracy_detail.hpp"
#include "numeric/eigenpair_detail.hpp"
#include "structure/pg_history_detail.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <utility>

namespace uvlas::io {
namespace {
using namespace structure::shell::history_detail;
using U = std::uint64_t;
constexpr U version = 1;
using numeric::Multiplier;
using numeric::PairAccuracy;
using numeric::WordPair;
std::string name(U attempt) {
    return "flutter_modes_v1_" + std::to_string(attempt);
}
U bits(double x) {
    return std::bit_cast<U>(x);
}
bool same(WordPair a, WordPair b) {
    return bits(a.hi) == bits(b.hi) && bits(a.lo) == bits(b.lo);
}
PairAccuracy admit(const ModeBinding& b, U count, Work& work) {
    work.charge();
    const auto& t = b.trial;
    const auto& p = b.policy;
    const auto& s = b.stamp;
    const auto& k = b.key;
    require(t.source == p.source.digest && t.requirements == p.requirements.digest && t.attempt &&
                t.branch && t.attempt == s.generation && s.model == k.model && s.trial == k.trial &&
                s.generation == k.generation && t.parent < t.attempt &&
                (t.parent != 0) == t.from.has_value(),
            Code::StaleGeneration);
    work.check(t.step);
    work.check(t.speed);
    if (t.from)
        work.check(*t.from);
    require(count && !b.diagonal.empty() && b.diagonal.size() == p.initial.size() &&
                std::isfinite(p.multiplier) && p.multiplier > 0 && t.step > 0 &&
                (!t.from || *t.from < t.speed),
            Code::InvalidInput);
    require(count <= work.cap.rows && count <= p.limits.candidates &&
                b.diagonal.size() <= work.cap.nonzeros / count &&
                b.diagonal.size() <= p.limits.order,
            limit);
    for (double d : b.diagonal) {
        work.charge();
        require(std::isfinite(d) && d > 0, Code::InvalidInput);
    }
    for (auto x : b.origin)
        require(std::isfinite(x.hi) && std::isfinite(x.lo), Code::InvalidInput);
    return flutter_detail::accuracy_for(p.checks, t.branch);
}
struct Save {
    Writer writer;
    void expect(U x) {
        writer.word(x);
    }
    void exact(const Q& x) {
        writer.scalar(x);
    }
    void real(double x) {
        require(std::isfinite(x), Code::InvalidInput);
        writer.word(bits(x));
    }
    void exponent(int x) {
        writer.word(std::bit_cast<U>(static_cast<std::int64_t>(x)));
    }
    void pivot(std::size_t x) {
        writer.word(x);
    }
};
struct Load {
    Reader reader;
    void expect(U x) {
        require(reader.word() == x, incompatible);
    }
    void exact(const Q& x) {
        require(reader.scalar() == x, incompatible);
    }
    void real(double& x) {
        x = std::bit_cast<double>(reader.word());
        require(std::isfinite(x));
    }
    void exponent(int& x) {
        const auto n = std::bit_cast<std::int64_t>(reader.word());
        require(std::in_range<int>(n));
        x = static_cast<int>(n);
    }
    void pivot(std::size_t& x) {
        const U n = reader.word();
        require(std::in_range<std::size_t>(n));
        x = static_cast<std::size_t>(n);
    }
};
template <class Codec>
void header(Codec& c, const ModeBinding& b, const PairAccuracy& accuracy, U count) {
    const auto& t = b.trial;
    const auto& s = b.stamp;
    const auto& k = b.key;
    c.expect(version);
    c.expect(count);
    c.expect(b.diagonal.size());
    // File digests are checked against the current journal by admit().
    // Byte identity of input files is not the restart compatibility rule.
    c.exact(t.step);
    c.exact(t.speed);
    for (auto x : {t.branch, t.attempt, t.parent})
        c.expect(x);
    if (t.from)
        c.exact(*t.from);
    for (auto x : {s.model, s.trial, s.generation, s.layout, s.scales, s.precision, s.transform,
                   s.backend, k.patch, k.basis})
        c.expect(x);
    for (auto x : b.origin) {
        c.expect(bits(x.hi));
        c.expect(bits(x.lo));
    }
    c.expect(bits(b.policy.multiplier));
    for (double d : b.diagonal)
        c.expect(bits(d));
    auto tolerance = [&](const numeric::EigenTolerance& x) {
        c.expect(bits(x.budget));
        c.expect(x.observation);
    };
    tolerance(accuracy.residual);
    tolerance(accuracy.normalization);
    c.expect(accuracy.backward.has_value());
    if (accuracy.backward)
        tolerance(*accuracy.backward);
}
// Version 1 stores right pairs checked by two real applications only.
// Invariant fields shared by all modes are reconstructed from the header.
template <class Codec, class Root>
void payload(Codec& c, Root& root) {
    auto complex = [&](auto& z) {
        c.real(z.real.hi);
        c.real(z.real.lo);
        c.real(z.imag.hi);
        c.real(z.imag.lo);
    };
    auto& p = root.pair;
    complex(p.eigenvalue);
    c.pivot(p.pivot);
    c.real(p.residual_upper);
    c.real(p.normalization_upper);
    if (p.backward_upper)
        c.real(*p.backward_upper);
    for (auto& x : p.vector)
        complex(x);
    for (auto* load : {&root.endpoint_loads.real, &root.endpoint_loads.imag}) {
        for (auto& x : load->local) {
            c.real(x.center.hi);
            c.real(x.center.lo);
            c.real(x.radius);
            c.exponent(x.exponent);
        }
        for (auto& x : load->mapping)
            c.real(x);
        for (auto& x : load->solve)
            c.real(x);
    }
}
bool matches(numeric::EigenTolerance a, numeric::EigenTolerance b) {
    return bits(a.budget) == bits(b.budget) && a.observation == b.observation && a.scope == b.scope;
}
numeric::MultiplierRates validate(const CheckedMode& root, const ModeBinding& b,
                                  const PairAccuracy& a, Work& work, Code error) {
    const auto& p = root.pair;
    const auto& r = p.requested;
    require(p.stamp == b.stamp && p.side == numeric::PairSide::Right && p.actions == 2 &&
                p.vector.size() == b.diagonal.size() &&
                std::ranges::equal(p.diagonal, b.diagonal) && p.multiplier == b.policy.multiplier &&
                matches(r.residual, a.residual) && matches(r.normalization, a.normalization) &&
                bool(r.backward) == bool(a.backward) &&
                (!r.backward || matches(*r.backward, *a.backward)),
            error);
    auto bounded = [](double x, double budget) { return x >= 0 && x <= budget; };
    require(bounded(p.residual_upper, a.residual.budget) &&
                bounded(p.normalization_upper, a.normalization.budget) &&
                bool(p.backward_upper) == bool(a.backward) &&
                (!p.backward_upper || bounded(*p.backward_upper, a.backward->budget)),
            error);
    for (const auto* load : {&root.endpoint_loads.real, &root.endpoint_loads.imag}) {
        require(load->key == b.key && std::ranges::equal(load->origin, b.origin, same), error);
        for (std::size_t i = 0; i < load->local.size(); ++i) {
            const auto& x = load->local[i];
            require(aero::detail::p1::packed_exponent(x.exponent) && std::isfinite(x.center.hi) &&
                        std::isfinite(x.center.lo) && std::isfinite(x.radius) && x.radius >= 0 &&
                        std::isfinite(load->mapping[i]) && load->mapping[i] >= 0 &&
                        std::isfinite(load->solve[i]) && load->solve[i] >= 0,
                    error);
        }
    }
    work.charge(p.vector.size());
    try {
        numeric::pair_detail::verify_normalization(p, work.cap.integer_bits, work.stop);
    } catch (Code code) {
        if (code == limit || code == Code::Cancelled)
            throw;
        throw error;
    } catch (const Failure&) {
        throw error;
    }
    auto rates = numeric::multiplier_rates(p.eigenvalue, b.trial.step, work.stop);
    if (!rates)
        throw rates.error();
    if (const auto& v = rates->principal) {
        work.check(v->growth.lower);
        work.check(v->growth.upper);
        work.check(v->angular_frequency.lower);
        work.check(v->angular_frequency.upper);
    }
    return std::move(*rates);
}
void verify(const CheckedMode& root, const ModeBinding& b, const PairAccuracy& a, Work& work) {
    auto rates = validate(root, b, a, work, Code::InvalidInput);
    const auto& v = root.rates;
    require(v.kind == rates.kind && v.at_static_boundary == rates.at_static_boundary &&
                bool(v.principal) == bool(rates.principal) &&
                (!v.principal ||
                 (v.principal->growth == rates.principal->growth &&
                  v.principal->angular_frequency == rates.principal->angular_frequency)),
            Code::InvalidInput);
}
template <class F>
auto run(const F& f) noexcept -> numeric::Result<decltype(f())> {
    try {
        return f();
    } catch (const Failure& e) {
        return std::unexpected(e);
    } catch (Code c) {
        return std::unexpected(Failure(c, "flutter.mode_chunk"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(limit, "flutter.mode_chunk"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(limit, "flutter.mode_chunk"));
    } catch (...) {
        return std::unexpected(Failure(corrupt, "flutter.mode_chunk"));
    }
}
using Proof = CaseHistory::Regularity;
void validate_proof(const Proof& proof, std::size_t order, Code error) {
    const auto& r = proof.rank;
    require(order && r.kind == numeric::BranchKind::Regular && r.state.lower == order &&
                r.state.upper == order && r.augmented.lower == order &&
                r.augmented.upper == order && r.contraction && *r.contraction >= 0 &&
                *r.contraction < 1 && proof.comparison_bytes && proof.comparison_actions,
            error);
}
void write_proof(Save& out, const Proof& proof) {
    out.expect(proof.rank.state.lower);
    out.expect(proof.comparison_bytes);
    out.expect(proof.comparison_actions);
    out.exact(*proof.rank.contraction);
}
std::string regular_name(U attempt) {
    return "flutter_regular_v1_" + std::to_string(attempt);
}
void verify_block(const CheckpointChunk& chunk, Work& work, U chunk_bytes) {
    require(chunk.bytes.size() <= chunk_bytes, limit);
    work.reserve<unsigned char>(chunk.bytes.size());
    require(chunk.dtype == ChunkType::U64 && chunk.shape.size() == 1 &&
            chunk.bytes.size() % 8 == 0 &&
            chunk.shape[0] == static_cast<std::int64_t>(chunk.bytes.size() / 8));
    require(checksum(chunk.bytes, work) == chunk.sha256);
}
numeric::Result<CheckpointChunk> encode_modes(const Proof* proof, std::size_t order,
                                              const ModeBinding& b,
                                              std::span<const CheckedMode> roots,
                                              structure::PgTraceLimits cap, U chunk_bytes,
                                              const std::stop_token& stop) noexcept {
    return run([&] {
        Work work{cap, stop};
        const auto a = admit(b, roots.size(), work);
        if (proof)
            validate_proof(*proof, order, Code::InvalidInput);
        const auto label = proof ? regular_name(b.trial.attempt) : name(b.trial.attempt);
        work.reserve<char>(label.size() + 1);
        work.reserve<std::int64_t>(1);
        const U budget = std::min(chunk_bytes, cap.bytes - work.bytes);
        Save size{{work, budget, nullptr}};
        header(size, b, a, roots.size());
        if (proof)
            write_proof(size, *proof);
        for (const auto& root : roots) {
            verify(root, b, a, work);
            payload(size, root);
        }
        const U used = budget - size.writer.remaining, padding = (8 - used % 8) % 8;
        require(padding <= size.writer.remaining, limit);
        const U n = used + padding;
        work.reserve<unsigned char>(n);
        CheckpointChunk block{label, ChunkType::U64, {static_cast<std::int64_t>(n / 8)}, {}, {}};
        block.bytes.reserve(n);
        Save out{{work, used, &block.bytes}};
        header(out, b, a, roots.size());
        if (proof)
            write_proof(out, *proof);
        for (const auto& root : roots)
            payload(out, root);
        require(!out.writer.remaining);
        block.bytes.resize(n, 0);
        block.sha256 = checksum(block.bytes, work);
        return block;
    });
}
numeric::Result<std::vector<CheckedMode>> decode_modes(Proof* proof, std::size_t order,
                                                       const CheckpointChunk& chunk,
                                                       const ModeBinding& b, std::size_t count,
                                                       structure::PgTraceLimits cap, U chunk_bytes,
                                                       const std::stop_token& stop) noexcept {
    return run([&] {
        Work work{cap, stop};
        const auto a = admit(b, count, work);
        require(chunk.name == (proof ? regular_name(b.trial.attempt) : name(b.trial.attempt)),
                incompatible);
        verify_block(chunk, work, chunk_bytes);
        Load in{{work, chunk.bytes}};
        header(in, b, a, count);
        if (proof) {
            in.expect(order);
            const auto bytes = in.reader.word();
            const auto actions = in.reader.word();
            *proof = {
                {numeric::BranchKind::Regular, {order, order}, {order, order}, in.reader.scalar()},
                bytes,
                actions};
            validate_proof(*proof, order, corrupt);
        }
        storage<CheckedMode>(work, count, 4);
        std::vector<CheckedMode> roots;
        roots.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            work.reserve<Multiplier>(b.diagonal.size());
            work.reserve<double>(b.diagonal.size());
            auto& root = roots.emplace_back();
            auto& p = root.pair;
            p.stamp = b.stamp;
            p.side = numeric::PairSide::Right;
            p.actions = 2;
            p.requested = a;
            if (a.backward)
                p.backward_upper.emplace();
            p.multiplier = b.policy.multiplier;
            p.diagonal.assign(b.diagonal.begin(), b.diagonal.end());
            p.vector.resize(b.diagonal.size());
            for (auto* load : {&root.endpoint_loads.real, &root.endpoint_loads.imag}) {
                load->key = b.key;
                load->origin = b.origin;
            }
            payload(in, root);
            root.rates = validate(root, b, a, work, corrupt);
        }
        const auto tail = in.reader.bytes;
        require(tail.size() < 8 && std::ranges::all_of(tail, [](auto x) { return !x; }));
        return roots;
    });
}
} // namespace
numeric::Result<SpectrumIndex> inspect_regular_spectrum(const CheckpointChunk& chunk,
                                                        const FlutterSearch& search,
                                                        structure::PgTraceLimits cap, U chunk_bytes,
                                                        const std::stop_token& stop) noexcept {
    return run([&] {
        Work work{cap, stop};
        work.charge();
        verify_block(chunk, work, chunk_bytes);
        Reader in{work, chunk.bytes};
        require(in.word() == version, incompatible);
        const U count = in.word(), dimension = in.word();
        require(count && dimension);
        require(count <= cap.rows && std::in_range<std::size_t>(count) &&
                    dimension <= cap.nonzeros / count,
                limit);
        require(in.scalar() == search.step, incompatible);
        auto speed = in.scalar();
        const U branch = in.word(), attempt = in.word(), parent = in.word();
        require(branch && attempt && parent < attempt && speed > 0);
        require(chunk.name == regular_name(attempt), incompatible);
        std::optional<Q> from;
        if (parent) {
            from = in.scalar();
            require(*from > 0 && *from < speed);
        }
        require(dimension <= in.bytes.size() / sizeof(double));
        return SpectrumIndex{{search.source.digest, search.requirements.digest, search.step, branch,
                              attempt, parent, std::move(from), std::move(speed)},
                             static_cast<std::size_t>(count)};
    });
}
numeric::Result<std::size_t> regular_spectrum_order(const StaticInput& input) noexcept {
    return run([&] {
        const auto& data = input.plate().input().data();
        // Scope of coupled::j1::static_rank: free positions, bound circulation,
        // and the Cartesian vertices of all released rows.
        require(data.window && data.free_transport &&
                    coupled::j1::supports_static_rank(data.chordwise, data.spanwise,
                                                      data.window->intervals),
                Code::Unsupported);
        const std::size_t span = data.spanwise,
                          extra = span + 3 * data.window->intervals * (span + 1);
        const auto columns = input.plate().trial().chart.data().free_columns.size();
        require(columns > 0, Code::InvalidInput);
        require(columns <= (std::numeric_limits<std::size_t>::max() - extra) / 3, limit);
        return 3 * columns + extra;
    });
}
void flutter_detail::verify_regularity(const StaticInput& input, const Proof& proof) {
    const auto order = regular_spectrum_order(input);
    if (!order)
        throw order.error();
    validate_proof(proof, *order, corrupt);
}
void flutter_detail::verify_modes(const ModeBinding& b, std::span<const CheckedMode> roots,
                                  Work& work) {
    const auto a = admit(b, roots.size(), work);
    for (const auto& root : roots)
        verify(root, b, a, work);
}
numeric::Result<CheckpointChunk> mode_chunk(const ModeBinding& b,
                                            std::span<const CheckedMode> roots,
                                            structure::PgTraceLimits cap, U bytes,
                                            const std::stop_token& stop) noexcept {
    return encode_modes(nullptr, 0, b, roots, cap, bytes, stop);
}
numeric::Result<std::vector<CheckedMode>>
restore_mode_chunk(const CheckpointChunk& chunk, const ModeBinding& b, std::size_t count,
                   structure::PgTraceLimits cap, U bytes, const std::stop_token& stop) noexcept {
    return decode_modes(nullptr, 0, chunk, b, count, cap, bytes, stop);
}
numeric::Result<CheckpointChunk> regular_spectrum_chunk(const ModeBinding& b,
                                                        std::span<const CheckedMode> roots,
                                                        const CaseHistory::Regularity& proof,
                                                        std::size_t order,
                                                        structure::PgTraceLimits cap, U bytes,
                                                        const std::stop_token& stop) noexcept {
    return encode_modes(&proof, order, b, roots, cap, bytes, stop);
}
numeric::Result<RegularSpectrum> restore_regular_spectrum(const CheckpointChunk& chunk,
                                                          const ModeBinding& b, std::size_t count,
                                                          std::size_t order,
                                                          structure::PgTraceLimits cap, U bytes,
                                                          const std::stop_token& stop) noexcept {
    CaseHistory::Regularity proof{};
    auto roots = decode_modes(&proof, order, chunk, b, count, cap, bytes, stop);
    if (!roots)
        return std::unexpected(roots.error());
    return RegularSpectrum{std::move(*roots), std::move(proof)};
}
} // namespace uvlas::io
