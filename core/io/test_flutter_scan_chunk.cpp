#include "app/catalog.hpp"
#include "app/flutter.hpp"
#include "io/flutter_scan_chunk.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <filesystem>
#include <utility>

namespace {
using namespace uvlas::io;
namespace num = uvlas::numeric;
namespace app = uvlas::app;
using num::Code;
using num::Failure;
constexpr uvlas::structure::PgTraceLimits cap{10000, 1000000, 10000000000ULL, 2000000000, 32768};
constexpr FlutterQueueLimits limits{32768, 8, 4};
constexpr std::uint64_t bytes = 1 << 20;
TEST_CASE("No flutter observations means no scan chunks", "[IO4-06][J1-D08]") {
    FlutterTrack empty{cap, {2, 100000}};
    const auto saved = flutter_scan_chunks(empty, limits, cap, bytes);
    REQUIRE(saved);
    REQUIRE(saved->empty());
    const auto read = restore_flutter_scan_chunks(*saved, empty, limits, cap, bytes);
    REQUIRE(read);
    REQUIRE(read->empty());
    REQUIRE_FALSE(
        restore_flutter_scan_chunks(std::array{CheckpointChunk{}}, empty, limits, cap, bytes));
    std::stop_source cancel;
    cancel.request_stop();
    REQUIRE_FALSE(flutter_scan_chunks(empty, limits, cap, bytes, cancel.get_token()));
    REQUIRE_FALSE(
        restore_flutter_scan_chunks(*saved, empty, limits, cap, bytes, cancel.get_token()));
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
// Two interleaved real Case branches and manufactured right vectors. Both
// moduli cross one. Only tests explicitly supplying synthetic evidence
// exercise the qualified path. No physical Case qualification is assumed.
struct Probe final : app::FlutterVisitor {
    FlutterTrack track{cap, {2, 100000}};
    std::size_t count = 2;
    const FlutterScanEvidence* snapshot{};
    std::vector<std::vector<CheckpointChunk>> prefixes;
    num::Result<void> visit(const FlutterSearch& search, const FlutterBranch& branch,
                            const FlutterInterval&, const FlutterTrial& t, CaseHistory::Owner h,
                            const std::stop_token& stop) noexcept override try {
        const auto key = h->endpoint_key();
        const num::EigenStamp stamp{key.model, key.trial, key.generation, 1, 1, 1, 1, 1};
        const auto added = track.append(
            search, t, *h, stamp, count,
            [&](std::size_t j) -> num::Result<CheckedMode> {
                num::PairCheck pair{};
                pair.stamp = stamp;
                pair.side = num::PairSide::Right;
                pair.vector.resize(h->order());
                pair.vector.at(t.from ? count - 1 - j : j).real.hi = 1.;
                pair.diagonal.assign(h->order(), 1.);
                pair.requested.residual.scope = pair.requested.normalization.scope = branch.id;
                pair.eigenvalue.imag.hi = (j == 0 ? 1. : -1.) * (t.from ? 2. : 0.5);
                auto rates = num::multiplier_rates(pair.eigenvalue, t.step, stop);
                if (!rates)
                    return std::unexpected(rates.error());
                CheckedMode m{std::move(pair), std::move(*rates), {}};
                m.endpoint_loads.real.key = m.endpoint_loads.imag.key = key;
                return m;
            },
            stop);
        return added;
    } catch (...) {
        return std::unexpected(Failure(Code::InvalidInput, "test.visit"));
    }
    num::Result<void> accepted(const FlutterQueue&, std::span<const CaseHistory::Parent>,
                               const FlutterProgress&,
                               const std::stop_token& stop) noexcept override try {
        if (snapshot) {
            auto saved = flutter_scan_chunks(track, limits, cap, bytes, stop, *snapshot);
            if (!saved)
                return std::unexpected(saved.error());
            prefixes.push_back(std::move(*saved));
        }
        if (track.points().size() == 4)
            return std::unexpected(Failure(Code::Cancelled, "test.four"));
        return {};
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "test.snapshot"));
    } catch (...) {
        return std::unexpected(Failure(Code::InvalidInput, "test.snapshot"));
    }
};
TEST_CASE("Flutter scan rechecks unresolved signs, modes and angles across interrupted branches",
          "[CS-02][J1-D07][J1-D08][IO4-06]") {
    const auto dir = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const auto checked = app::load_case(dir / "solve-flutter-visit-free-zero.json");
    REQUIRE(checked);
    Probe probe;
    auto visit = app::visit_flutter(*checked, dir / "solve-flutter-visit-free-zero.si", probe);
    REQUIRE_FALSE(visit);
    CAPTURE(visit.error().operation.data());
    REQUIRE(std::string_view(visit.error().operation.data()) == "test.four");
    const auto& track = probe.track;
    REQUIRE(track.points().size() == 4);
    auto saved = flutter_scan_chunks(track, limits, cap, bytes);
    REQUIRE(saved);
    REQUIRE(saved->size() == 2);
    REQUIRE(saved->front().name == "flutter_scan_v1_1");
    REQUIRE(saved->back().name == "flutter_scan_v1_2");
    std::ranges::reverse(*saved);
    auto load = [&](const std::vector<CheckpointChunk>& input) {
        return restore_flutter_scan_chunks(input, track, limits, cap, bytes);
    };
    const auto result = load(*saved);
    REQUIRE(result);
    REQUIRE(result->size() == 2);
    for (std::size_t j = 0; j < 2; ++j) {
        const auto& scan = result->at(j);
        const auto direct = track.scan(j + 1, limits, {}, {});
        REQUIRE(direct);
        REQUIRE(*direct == scan);
        REQUIRE(scan.seed.attempt == j + 1);
        REQUIRE(scan.interrupted);
        REQUIRE(scan.intervals.empty());
        REQUIRE(scan.signs.size() == 2);
        for (const auto& row : scan.signs)
            REQUIRE(row == std::vector<num::GrowthSign>{num::GrowthSign::Unresolved,
                                                        num::GrowthSign::Unresolved});
    }
    // The two-dimensional group may have its own crossing. Confirming
    // members' eligibility cannot split that group into individual links.
    unsigned calls = 0;
    const FlutterScanEvidence grouped{
        [](const TrackedSpectrum&, std::size_t) -> num::Result<ModeQualification> {
            return ModeQualification{Rational(1, 16), true};
        },
        [&](const auto&, std::size_t, const auto&, std::size_t) -> num::Result<bool> {
            ++calls;
            return true;
        }};
    const auto blocks = flutter_scan_chunks(track, limits, cap, bytes, {}, grouped);
    REQUIRE(blocks);
    const auto unpaired =
        restore_flutter_scan_chunks(*blocks, track, limits, cap, bytes, {}, grouped);
    REQUIRE(unpaired);
    REQUIRE(unpaired->size() == 2);
    for (const auto& row : *unpaired) {
        REQUIRE(row.interrupted);
        REQUIRE(row.intervals.empty());
        const auto cluster = track.scan_groups(
            row.seed.attempt, limits, grouped.qualify,
            [](const auto&, const auto&, const auto&) -> num::Result<bool> { return true; });
        REQUIRE(cluster);
        REQUIRE(cluster->intervals.size() == 1);
    }
    REQUIRE(calls == 0);
    REQUIRE_FALSE(load(*blocks));
    std::vector<GrowthPoint> chain;
    for (const auto& p : track.points()) {
        if (p.trial.branch != result->front().seed.branch)
            continue;
        GrowthPoint point{p.trial, {}, {}};
        for (const auto& root : p.roots)
            point.roots.push_back({root.rates, {}, false});
        for (std::size_t i = 0; i < p.from_parent.size(); ++i)
            point.from_parent.push_back({p.from_parent[i], p.angles.at(i), false});
        chain.push_back(std::move(point));
    }
    REQUIRE(chain.size() == 2);
    REQUIRE_FALSE(chain.back().from_parent.empty());
    // Manufacture other valid v1 payloads with correct checksums. Verification
    // must compare against the track even when signs or links look plausible.
    auto encode = [&](const std::vector<GrowthPoint>& points) {
        const auto scan = critical_intervals(points, limits);
        REQUIRE(scan);
        auto chunk = critical_chunk(points, *scan, limits, cap, bytes);
        REQUIRE(chunk);
        auto changed = *saved;
        chunk->name = changed.back().name;
        changed.back() = std::move(*chunk);
        return changed;
    };
    REQUIRE(encode(chain) == *saved);
    auto changed = chain;
    auto& links = changed.back().from_parent;
    auto& angle = links.front().angle;
    angle = angle == num::AngleDecision::Within ? num::AngleDecision::Exceeds
                                                : num::AngleDecision::Within;
    REQUIRE_FALSE(load(encode(changed)));
    changed = chain;
    for (auto& edge : changed.back().from_parent)
        for (auto& id : edge.group.observed)
            id = 1 - id;
    REQUIRE_FALSE(load(encode(changed)));
    changed = chain;
    changed.back().from_parent.front().confirmed = true;
    REQUIRE_FALSE(load(encode(changed)));
    changed = chain;
    for (auto& p : changed)
        for (auto& root : p.roots) {
            root.eligible = true;
            root.uncertainty = 0;
        }
    REQUIRE_FALSE(load(encode(changed)));
    changed = chain;
    changed.front().roots[0].rates.principal->growth.lower -= 1;
    REQUIRE_FALSE(load(encode(changed)));
    auto bad = *saved;
    bad.pop_back();
    REQUIRE_FALSE(load(bad));
    bad = *saved;
    bad.front() = bad.back();
    REQUIRE_FALSE(load(bad));
    bad = *saved;
    std::swap(bad.front().name, bad.back().name);
    REQUIRE_FALSE(load(bad));
    bad = *saved;
    bad.front().bytes.front() ^= 1;
    REQUIRE_FALSE(load(bad));
    for (const FlutterQueueLimits small :
         {FlutterQueueLimits{32768, 7, 4}, FlutterQueueLimits{32768, 8, 3},
          FlutterQueueLimits{1, 8, 4}}) {
        REQUIRE_FALSE(flutter_scan_chunks(track, small, cap, bytes));
        REQUIRE_FALSE(restore_flutter_scan_chunks(*saved, track, small, cap, bytes));
    }
    auto small = cap;
    small.bytes = 1;
    REQUIRE_FALSE(flutter_scan_chunks(track, limits, small, bytes));
    REQUIRE_FALSE(restore_flutter_scan_chunks(*saved, track, limits, small, bytes));
    small = cap;
    small.actions = 1;
    REQUIRE_FALSE(flutter_scan_chunks(track, limits, small, bytes));
    REQUIRE_FALSE(restore_flutter_scan_chunks(*saved, track, limits, small, bytes));
    small = cap;
    small.nonzeros = 7;
    REQUIRE_FALSE(flutter_scan_chunks(track, limits, small, bytes));
    REQUIRE_FALSE(restore_flutter_scan_chunks(*saved, track, limits, small, bytes));
    const auto largest = std::max(saved->front().bytes.size(), saved->back().bytes.size());
    REQUIRE_FALSE(flutter_scan_chunks(track, limits, cap, largest - 1));
    REQUIRE_FALSE(restore_flutter_scan_chunks(*saved, track, limits, cap, largest - 1));
    REQUIRE(flutter_scan_chunks(track, limits, cap, largest));
    REQUIRE(restore_flutter_scan_chunks(*saved, track, limits, cap, largest));
}
TEST_CASE("Flutter scan replays individual evidence independently on interleaved branches",
          "[CS-02][J1-D07][J1-D08][IO4-06]") {
    const auto dir = std::filesystem::path(UVLAS_PLATE_INPUTS);
    auto checked = app::load_case(dir / "solve-flutter-visit-free-zero.json");
    REQUIRE(checked);
    Probe probe;
    probe.count = 1;
    const auto visit =
        app::visit_flutter(*checked, dir / "solve-flutter-visit-free-zero.si", probe);
    REQUIRE_FALSE(visit);
    REQUIRE(std::string_view(visit.error().operation.data()) == "test.four");
    const auto& track = probe.track;
    REQUIRE(track.points().size() == 4);

    // Different bounds at each point; even a change that preserves every
    // growth sign must not pass the byte comparison.
    Rational extra = 0;
    bool eligible = true;
    unsigned roots = 0, links = 0;
    const FlutterScanEvidence evidence{
        [&](const TrackedSpectrum& p, std::size_t j) -> num::Result<ModeQualification> {
            ++roots;
            return ModeQualification{Rational(p.trial.attempt, 16) + extra,
                                     eligible &&
                                         p.roots.at(j).pair.stamp.generation == p.trial.attempt};
        },
        [&](const TrackedSpectrum& a, std::size_t i, const TrackedSpectrum& b,
            std::size_t j) -> num::Result<bool> {
            ++links;
            return i == 0 && j == 0 && a.trial.attempt == b.trial.parent &&
                   a.trial.branch == b.trial.branch;
        }};
    auto saved = flutter_scan_chunks(track, limits, cap, bytes, {}, evidence);
    REQUIRE(saved);
    REQUIRE(saved->size() == 2);
    REQUIRE(roots == 4);
    REQUIRE(links == 2);
    std::ranges::reverse(*saved);
    auto load = [&](const FlutterScanEvidence& input) {
        return restore_flutter_scan_chunks(*saved, track, limits, cap, bytes, {}, input);
    };
    const auto scans = load(evidence);
    REQUIRE(scans);
    REQUIRE(scans->size() == 2);
    REQUIRE(roots == 8);
    REQUIRE(links == 4);
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& scan = scans->at(i);
        const auto direct = track.scan(i + 1, limits, evidence.qualify, evidence.confirm);
        REQUIRE(direct);
        REQUIRE(scan == *direct);
        REQUIRE_FALSE(scan.interrupted);
        REQUIRE(scan.signs == std::vector<std::vector<num::GrowthSign>>{
                                  {num::GrowthSign::Decaying}, {num::GrowthSign::Growing}});
        REQUIRE(scan.intervals.size() == 1);
        const auto& bracket = scan.intervals.front();
        REQUIRE(bracket.lower.attempt == i + 1);
        REQUIRE(bracket.upper.attempt == i + 3);
        REQUIRE(bracket.lower.speed == 6);
        REQUIRE(bracket.upper.speed == 7);
        const auto& rate = track.points().front().roots.front().rates.principal->growth;
        REQUIRE(bracket.lower.growth.upper == rate.upper + Rational(i + 1, 16));
    }
    REQUIRE_FALSE(load({}));
    REQUIRE_FALSE(load({evidence.qualify, {}}));
    REQUIRE_FALSE(load({{}, evidence.confirm}));
    extra = Rational(1, 64);
    REQUIRE_FALSE(load(evidence));
    extra = 0;
    eligible = false;
    REQUIRE_FALSE(load(evidence));
    eligible = true;
    extra = -1;
    const auto negative = flutter_scan_chunks(track, limits, cap, bytes, {}, evidence);
    REQUIRE_FALSE(negative);
    REQUIRE(negative.error().code == Code::InvalidInput);
    extra = 0;
    const auto unresolved = flutter_scan_chunks(track, limits, cap, bytes);
    REQUIRE(unresolved);
    REQUIRE_FALSE(
        restore_flutter_scan_chunks(*unresolved, track, limits, cap, bytes, {}, evidence));
    const FlutterScanEvidence missing{
        evidence.qualify,
        [](const auto&, std::size_t, const auto&, std::size_t) -> num::Result<bool> {
            return std::unexpected(Failure(Code::PrecisionUnresolved, "test.link"));
        }};
    auto failed = flutter_scan_chunks(track, limits, cap, bytes, {}, missing);
    REQUIRE_FALSE(failed);
    REQUIRE(failed.error().code == Code::PrecisionUnresolved);
    auto replay = load(missing);
    REQUIRE_FALSE(replay);
    REQUIRE(std::string_view(replay.error().operation.data()) == "test.link");
}
TEST_CASE("Group scans verify every stored branch before visiting the remaining points",
          "[CS-02][J1-D07][J1-D08][IO4-06]") {
    const auto dir = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const auto checked = app::load_case(dir / "solve-flutter-visit-free-zero.json");
    REQUIRE(checked);
    // Independent test evidence for one two-dimensional subspace per branch.
    // A wrong correspondence at one cut must stop before inspecting its suffix.
    std::uint64_t seen = 0, changed = 0;
    const FlutterScanEvidence evidence{
        [&](const TrackedSpectrum& p, std::size_t j) -> num::Result<ModeQualification> {
            seen = std::max(seen, p.trial.attempt);
            return ModeQualification{Rational(j + (p.trial.attempt == changed ? 2 : 1), 16), true};
        },
        [](const auto&, std::size_t, const auto&, std::size_t) -> num::Result<bool> {
            return std::unexpected(Failure(Code::InvalidInput, "test.individual"));
        },
        [](const TrackedSpectrum& a, const TrackedSpectrum& b,
           const num::RootGroup& group) -> num::Result<bool> {
            return a.trial.branch == b.trial.branch && a.trial.attempt == b.trial.parent &&
                   group.reference.size() == 2 && group.observed.size() == 2;
        }};
    Probe probe;
    probe.snapshot = &evidence;
    const auto visit =
        app::visit_flutter(*checked, dir / "solve-flutter-visit-free-zero.si", probe);
    REQUIRE_FALSE(visit);
    REQUIRE(std::string_view(visit.error().operation.data()) == "test.four");
    REQUIRE(probe.prefixes.size() == 4);
    const auto& track = probe.track;
    std::vector<GroupCriticalScan> expected;
    for (unsigned seed : {1U, 2U}) {
        auto direct = track.scan_groups(seed, limits, evidence.qualify, evidence.confirm_group);
        REQUIRE(direct);
        REQUIRE_FALSE(direct->interrupted);
        REQUIRE(direct->intervals.size() == 1);
        const auto& hit = direct->intervals.front();
        REQUIRE(hit.lower.attempt == seed);
        REQUIRE(hit.upper.attempt == seed + 2);
        REQUIRE(hit.lower.members == std::vector<std::size_t>{0, 1});
        REQUIRE(hit.upper.members == hit.lower.members);
        REQUIRE(hit.lower.growth.upper < 0);
        REQUIRE(hit.upper.growth.lower > 0);
        expected.push_back(std::move(*direct));
    }
    const auto replay = [&](std::size_t count, const auto& blocks,
                            const FlutterScanEvidence& proof) {
        return resume_flutter_group_scans(blocks, count, track, limits, cap, bytes, proof);
    };
    for (std::size_t cut = 1; cut <= 4; ++cut) {
        CAPTURE(cut);
        auto& blocks = probe.prefixes.at(cut - 1);
        std::ranges::reverse(blocks);
        const auto resumed = replay(cut, blocks, evidence);
        REQUIRE(resumed);
        REQUIRE(*resumed == expected);
        REQUIRE_FALSE(replay(cut - 1, blocks, evidence));
        REQUIRE_FALSE(replay(cut + 1, blocks, evidence));
        for (changed = 1; changed <= cut; ++changed) {
            seen = 0;
            const auto stale = replay(cut, blocks, evidence);
            REQUIRE_FALSE(stale);
            REQUIRE(stale.error().code == Code::CheckpointCorrupt);
            REQUIRE(seen == cut);
        }
        changed = 0;
    }
    const auto& three = probe.prefixes.at(2);
    auto unconfirmed = evidence;
    unconfirmed.confirm_group = {};
    seen = 0;
    REQUIRE_FALSE(replay(3, three, unconfirmed));
    REQUIRE(seen == 3);
    auto missing = three;
    missing.pop_back();
    REQUIRE_FALSE(replay(3, missing, evidence));
    const auto& full = probe.prefixes.back();
    const auto individual =
        restore_flutter_scan_chunks(full, track, limits, cap, bytes, {}, evidence);
    REQUIRE(individual);
    REQUIRE(individual->size() == 2);
    for (const auto& scan : *individual) {
        REQUIRE(scan.interrupted);
        REQUIRE(scan.intervals.empty());
    }
    const auto old = flutter_scan_chunks(track, limits, cap, bytes);
    REQUIRE(old);
    const auto unresolved = replay(4, *old, {});
    REQUIRE(unresolved);
    REQUIRE(unresolved->size() == 2);
    for (const auto& scan : *unresolved) {
        REQUIRE(scan.interrupted);
        REQUIRE(scan.intervals.empty());
    }
    REQUIRE_FALSE(replay(4, *old, evidence));
    REQUIRE_FALSE(replay(4, full, {}));
    std::stop_source stop;
    stop.request_stop();
    auto cancelled =
        resume_flutter_group_scans(full, 4, track, limits, cap, bytes, evidence, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    const auto tiny =
        resume_flutter_group_scans(three, 3, track, {32768, 7, 4}, cap, bytes, evidence);
    REQUIRE_FALSE(tiny);
    REQUIRE(tiny.error().code == Code::ResourceExceeded);
}
#endif
} // namespace
