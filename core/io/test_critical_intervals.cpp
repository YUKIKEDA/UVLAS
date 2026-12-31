#include "io/checkpoint_directory.hpp"
#include "io/critical_chunk.hpp"
#include "io/execution_chunk.hpp"
#include "io/flutter_queue_chunk.hpp"

#include <boost/hash2/sha2.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <fstream>
#include <numbers>

namespace {
using namespace uvlas::numeric;
using namespace uvlas::io;
using Q = boost::multiprecision::cpp_rational;
constexpr FlutterQueueLimits limits{4096, 64, 32};
using Basis = std::array<std::array<Multiplier, 2>, 2>;
void match(GrowthPoint& point, const Basis& prior, const Basis& current) {
    std::array<ModeSamples, 2> from{{{1, prior[0]}, {1, prior[1]}}},
        to{{{1, current[0]}, {1, current[1]}}};
    std::array<WordPair, 2> mass{{{1, 0}, {1, 0}}};
    const auto groups = mass_mac_groups(from, to, 1, mass, Q(9) / 10, {2, 1000000});
    REQUIRE(groups);
    for (const auto& group : *groups)
        point.from_parent.push_back({group, AngleDecision::Within, true});
}

// The two exact oscillators have displacement axes R(0.03 U)e_j.
// Supply the positive-frequency representatives of the conjugate pairs.
GrowthPoint evaluate(const FlutterTrial& trial, Basis& prior,
                     std::array<Multiplier, 2>* roots = nullptr) {
    const double u = trial.speed.convert_to<double>();
    const double c = std::cos(.03 * u), s = std::sin(.03 * u);
    Basis current{};
    GrowthPoint point{trial, {}, {}};
    for (int j : {0, 1}) {
        const bool a = (j == 0) == (u <= 10); // sort by increasing frequency
        const double g = a ? .03 * (u - 10) : .05 * (u - 14);
        const double f = a ? 1 + .03 * u : 2 - .07 * u;
        const double phase = 2 * std::numbers::pi * f / 50;
        const double radius = std::exp(g / 50);
        const Multiplier root{{radius * std::cos(phase), 0}, {radius * std::sin(phase), 0}};
        if (roots)
            roots->at(static_cast<std::size_t>(j)) = root;
        auto rates = multiplier_rates(root, trial.step);
        REQUIRE(rates);
        point.roots.push_back({std::move(*rates), Q(1) / 10000, true});
        current[static_cast<std::size_t>(j)] = {Multiplier{{a ? c : -s, 0}, {}},
                                                Multiplier{{a ? s : c, 0}, {}}};
    }

    if (trial.from)
        match(point, prior, current);
    prior = current;
    return point;
}
std::vector<GrowthPoint> scan(std::initializer_list<int> speeds) {
    std::vector<GrowthPoint> points;
    Basis prior{};
    std::uint64_t k = 0;
    for (int speed : speeds) {
        FlutterTrial trial{{}, {}, Q(1) / 50, 1, k + 1, k, {}, speed};
        if (k)
            trial.from = points.back().trial.speed;
        points.push_back(evaluate(trial, prior));
        ++k;
    }
    return points;
}
TEST_CASE("Frequency reversal retains both signed crossings without promoting neutral samples",
          "[eigen][J1-D07][J1-D08]") {
    const auto coarse = critical_intervals(scan({6, 9, 12, 15, 18}), limits);
    REQUIRE(coarse);
    REQUIRE_FALSE(coarse->interrupted);
    REQUIRE(coarse->intervals.size() == 2);
    const auto fine = critical_intervals(scan({6, 9, 10, 12, 14, 15, 18}), limits);
    REQUIRE(fine);
    REQUIRE(fine->signs[2][0] == GrowthSign::Unresolved);
    REQUIRE(fine->signs[4][0] == GrowthSign::Unresolved);
    REQUIRE(fine->intervals.size() == 2);
    for (const auto* result : {&*coarse, &*fine}) {
        const auto& [a, b] = result->intervals.front();
        REQUIRE(a.speed == 9);
        REQUIRE(b.speed == 12);
        REQUIRE(a.root == 0);
        REQUIRE(b.root == 1);
        const auto& [c, d] = result->intervals.back();
        REQUIRE(c.speed == 12);
        REQUIRE(d.speed == 15);
        REQUIRE(c.root == 0);
        REQUIRE(d.root == 0);
        for (const auto& range : result->intervals) {
            REQUIRE(range.lower.growth.upper < 0);
            REQUIRE(range.upper.growth.lower > 0);
        }
    }
}
TEST_CASE("A re-stabilized mode can give a second distinct crossing", "[eigen][J1-D08]") {
    auto points = scan({9, 12, 15, 18});
    // Restart the first oscillator's growth law after 12 m/s. The other
    // stays decaying. Leave the physical displacement correspondence intact.
    points[2].roots[1] = points[0].roots[0];
    points[3].roots[1] = points[1].roots[1];
    points[2].roots[0] = points[1].roots[0];
    points[3].roots[0] = points[1].roots[0];
    const auto first = critical_intervals(std::span(points).first(2), limits);
    const auto whole = critical_intervals(points, limits);
    REQUIRE(first);
    REQUIRE(whole);
    REQUIRE(first->intervals.size() == 1);
    REQUIRE(whole->intervals.size() == 2);
    REQUIRE(first->intervals.front() == whole->intervals.front());
    REQUIRE(whole->intervals.back().lower.speed == 15);
    REQUIRE(whole->intervals.back().upper.speed == 18);
    REQUIRE(whole->intervals.back().lower.root == 1);
    REQUIRE(whole->intervals.back().upper.root == 1);
}
TEST_CASE("Growth uncertainty and a broken association cannot manufacture an endpoint",
          "[eigen][J1-D08]") {
    auto points = scan({9, 12});
    const auto normal = critical_intervals(points, limits);
    REQUIRE(normal);
    REQUIRE(normal->intervals.size() == 1);
    auto& a = points.front().roots[0];
    auto& b = points.back().roots[1];
    auto& links = points.back().from_parent;
    SECTION("upper bound touches zero") {
        a.uncertainty = -a.rates.principal->growth.upper;
    }
    SECTION("lower bound touches zero") {
        b.uncertainty = b.rates.principal->growth.lower;
    }
    SECTION("missing uncertainty") {
        b.uncertainty.reset();
    }
    SECTION("ambiguous physical identity") {
        for (auto& link : links)
            link.confirmed = false;
    }
    SECTION("unresolved angle") {
        for (auto& link : links)
            link.angle = AngleDecision::Unresolved;
    }
    SECTION("cluster pass cannot identify individual members") {
        links = {{{{0, 1}, {0, 1}}, AngleDecision::Within, true}};
    }
    SECTION("unqualified mode") {
        a.eligible = false;
    }
    SECTION("real root") {
        b.rates.kind = RootKind::PositiveReal;
    }
    SECTION("crossing in reverse") {
        std::swap(a, b);
    }
    const auto result = critical_intervals(points, limits);
    REQUIRE(result);
    REQUIRE(result->intervals.empty());
    if (a.eligible && b.rates.kind == RootKind::Oscillatory &&
        (links.size() == 2 && links[0].confirmed && links[0].angle == AngleDecision::Within))
        REQUIRE_FALSE(result->interrupted);
    else
        REQUIRE(result->interrupted);
}
TEST_CASE("Critical scan validates predecessor, branch and input budgets", "[eigen][J1-D08]") {
    auto points = scan({9, 12});
    auto& next = points.back();
    auto budget = limits;
    std::stop_source stop;
    auto expected = Code::InvalidInput;
    SECTION("other Case") {
        next.trial.source[0] = 1;
    }
    SECTION("other policy") {
        next.trial.requirements[0] = 1;
    }
    SECTION("reused attempt") {
        next.trial.attempt = 1;
    }
    SECTION("other step") {
        next.trial.step = 1;
    }
    SECTION("other branch") {
        next.trial.branch = 9;
    }
    SECTION("other speed") {
        next.trial.from = 6;
    }
    SECTION("other parent") {
        next.trial.parent = 0;
    }
    SECTION("duplicate root") {
        next.from_parent[1] = next.from_parent[0];
    }
    SECTION("negative Ug") {
        next.roots[0].uncertainty = -1;
    }
    SECTION("observations") {
        budget.rows = 3;
        expected = Code::ResourceExceeded;
    }
    SECTION("bits") {
        budget.bits = 8;
        expected = Code::ResourceExceeded;
    }
    SECTION("points") {
        budget.trials = 1;
        expected = Code::ResourceExceeded;
    }
    SECTION("cancellation") {
        stop.request_stop();
        expected = Code::Cancelled;
    }
    const auto r = critical_intervals(points, budget, stop.get_token());
    REQUIRE_FALSE(r);
    REQUIRE(r.error().code == expected);
}
FlutterSearch manufactured_search() {
    const auto angle = [] {
        return SiRecipe::requirement(DecimalLiteral{"1"}, {0, 0, 0, 1}, {16, 16, 4, 100}).value();
    };
    const auto scalar = [] {
        return SiRecipe::requirement(DecimalLiteral{"0"}, {}, {16, 16, 4, 100}).value();
    };
    ConvertedQuantity bound{{}, 1, angle(), angle(), scalar(), scalar(), {1., 0., 0}};
    return {{},
            {},
            Q(1) / 50,
            {{6, 18}},
            {{1, FlutterContinuation{1, 1, 1, 1, 13, 0, false}}},
            Q(1) / 25,
            0,
            Q(1) / 10000,
            13,
            0,
            Q(9) / 10,
            0,
            0,
            std::move(bound),
            {1},
            {1},
            {1},
            1};
}
TEST_CASE("Two rotating modes resume at every queue boundary without reevaluating a speed",
          "[eigen][J1-D08]") {
    const auto search = manufactured_search();
    const auto reference = scan({6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18});
    const auto uninterrupted = critical_intervals(reference, limits);
    REQUIRE(uninterrupted);
    REQUIRE(uninterrupted->intervals.size() == 2);
    REQUIRE(uninterrupted->intervals[0].lower.speed == 9);
    REQUIRE(uninterrupted->intervals[0].upper.speed == 11);
    REQUIRE(uninterrupted->intervals[0].lower.root == 0);
    REQUIRE(uninterrupted->intervals[0].upper.root == 1);
    REQUIRE(uninterrupted->intervals[1].lower.speed == 13);
    REQUIRE(uninterrupted->intervals[1].upper.speed == 15);
    REQUIRE(uninterrupted->signs[4][0] == GrowthSign::Unresolved);
    REQUIRE(uninterrupted->signs[8][0] == GrowthSign::Unresolved);
    for (std::size_t cut = 0; cut <= reference.size(); ++cut) {
        CAPTURE(cut);
        auto queue = FlutterQueue::make(search, limits);
        REQUIRE(queue);
        std::vector<GrowthPoint> points;
        std::vector<Basis> observations;
        std::vector<FlutterTrial> keys;
        std::array<unsigned, 13> evaluations{};
        auto advance = [&](FlutterQueue& work) {
            const auto request = work.next();
            REQUIRE(request);
            REQUIRE(*request);
            const auto& trial = **request;
            const auto i = points.size();
            REQUIRE(trial == reference.at(i).trial);
            auto& count = evaluations.at((trial.speed - 6).convert_to<std::size_t>());
            ++count;
            REQUIRE(count == 1);
            Basis previous = i ? observations.back() : Basis{};
            auto next = evaluate(trial, previous);
            REQUIRE(work.submit(trial, i ? FlutterReport::Corrected : FlutterReport::Seed));
            points.push_back(std::move(next));
            observations.push_back(previous);
            keys.push_back(trial);
        };
        while (points.size() < cut)
            advance(*queue);
        const auto pending = queue->next();
        REQUIRE(pending);
        auto stale = *pending;
        if (stale)
            stale->speed += Q(1) / (Q(1ULL << 40) * Q(1ULL << 40));
        else
            stale = reference.back().trial;
        const auto rejected =
            FlutterQueue::restore(search, limits, queue->journal(), queue->ranges(), keys, stale);
        REQUIRE_FALSE(rejected);
        REQUIRE(rejected.error().code == Code::CheckpointCorrupt);
        const auto saved = points;
        std::optional<CriticalScan> prefix;
        if (cut) {
            auto before = critical_intervals(saved, limits);
            REQUIRE(before);
            prefix = std::move(*before);
        }
        auto resumed = FlutterQueue::restore(search, limits, queue->journal(), queue->ranges(),
                                             keys, *pending);
        REQUIRE(resumed);
        for (std::size_t i = 1; i < cut; ++i) {
            points[i].from_parent.clear();
            match(points[i], observations[i - 1], observations[i]);
        }
        if (prefix) {
            const auto recovered = resume_critical_intervals(points, saved, *prefix, limits);
            REQUIRE(recovered);
            REQUIRE(*recovered == *prefix);
        }
        while (points.size() < reference.size())
            advance(*resumed);
        const auto done = resumed->next();
        REQUIRE(done);
        REQUIRE_FALSE(*done);
        const auto result = prefix ? resume_critical_intervals(points, saved, *prefix, limits)
                                   : critical_intervals(points, limits);
        REQUIRE(result);
        REQUIRE(*result == *uninterrupted);
        for (auto count : evaluations)
            REQUIRE(count == 1);
    }
}
TEST_CASE("Interval replay rejects modified mode links, observations and saved decisions",
          "[eigen][J1-D08]") {
    const auto points = scan({6, 9, 10, 12, 14, 15, 18});
    auto saved = std::vector<GrowthPoint>(points.begin(), points.begin() + 5);
    auto prefix = critical_intervals(saved, limits);
    REQUIRE(prefix);
    SECTION("ambiguous sign") {
        prefix->signs[2][0] = GrowthSign::Growing;
    }
    SECTION("earlier correspondence") {
        saved.resize(2);
        prefix = critical_intervals(saved, limits);
        REQUIRE(prefix);
        REQUIRE(prefix->intervals.empty());
        std::swap(saved[1].from_parent[0].group.observed, saved[1].from_parent[1].group.observed);
    }
    SECTION("ambiguous physical identity") {
        saved[2].from_parent[0].confirmed = false;
    }
    SECTION("unresolved angle") {
        saved[2].from_parent[0].angle = AngleDecision::Unresolved;
    }
    SECTION("missing observation") {
        saved.pop_back();
    }
    SECTION("duplicate observation") {
        saved[2] = saved[1];
    }
    SECTION("growth uncertainty") {
        saved[0].roots[0].uncertainty.reset();
    }
    SECTION("frequency") {
        saved[0].roots[0].rates.principal->angular_frequency.lower += Q(1) / 1000;
    }
    SECTION("interval") {
        prefix->intervals.at(0).upper.speed += Q(1) / (Q(1ULL << 40) * Q(1ULL << 40));
    }
    SECTION("false interruption") {
        prefix->interrupted = true;
    }
    const auto result = resume_critical_intervals(points, saved, *prefix, limits);
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == Code::CheckpointCorrupt);
}
TEST_CASE("An unresolved cluster still breaks the mode chain after resuming", "[eigen][J1-D08]") {
    auto points = scan({6, 9, 10, 12, 14, 15, 18});
    points[2].from_parent = {{{{0, 1}, {0, 1}}, AngleDecision::Within, true}};
    const auto uninterrupted = critical_intervals(points, limits);
    REQUIRE(uninterrupted);
    REQUIRE(uninterrupted->interrupted);
    REQUIRE(uninterrupted->intervals.size() == 1);
    REQUIRE(uninterrupted->intervals.front().lower.speed == 12);
    REQUIRE(uninterrupted->intervals.front().upper.speed == 15);
    for (std::size_t cut = 1; cut <= points.size(); ++cut) {
        const auto saved = std::span(points).first(cut);
        const auto prefix = critical_intervals(saved, limits);
        REQUIRE(prefix);
        const auto replay = resume_critical_intervals(points, saved, *prefix, limits);
        REQUIRE(replay);
        REQUIRE(*replay == *uninterrupted);
    }
}

constexpr uvlas::structure::PgTraceLimits cap{32, 64, 32ULL << 20, 10000000, 4096};
constexpr std::uint64_t bytes = 1 << 20;
void digest(CheckpointChunk& block) {
    boost::hash2::sha2_256 hash;
    hash.update(block.bytes.data(), block.bytes.size());
    std::ranges::copy(hash.result(), block.sha256.begin());
}
TEST_CASE("Critical chunk binds observations and decisions independently of raw input spelling",
          "[eigen][J1-D08]") {
    auto points = scan({6, 9, 10, 12, 14, 15, 18});
    const auto original = critical_intervals(points, limits);
    REQUIRE(original);
    const auto saved = critical_chunk(points, *original, limits, cap, bytes);
    REQUIRE(saved);
    REQUIRE(saved->name == "flutter_critical_v1");
    REQUIRE(saved->dtype == ChunkType::U64);
    REQUIRE(saved->shape.size() == 1);
    REQUIRE(saved->shape[0] == static_cast<std::int64_t>(saved->bytes.size() / 8));
    REQUIRE(saved->bytes.size() % 8 == 0);
    REQUIRE(saved->bytes[0] == 1);
    REQUIRE(saved->bytes[8] == points.size());
    const auto size = saved->bytes.size();
    const auto exact = critical_chunk(points, *original, limits, cap, size);
    REQUIRE(exact);
    REQUIRE(*exact == *saved);
    for (auto& p : points) {
        p.trial.source[0] = 1;
        p.trial.requirements[0] = 2;
    }
    const auto resumed = restore_critical_chunk(*saved, points, limits, cap, size);
    REQUIRE(resumed);
    REQUIRE(resumed->seed == points.front().trial);
    REQUIRE(resumed->intervals == original->intervals);
    REQUIRE(resumed->signs == original->signs);
    const auto rebound = critical_chunk(points, *resumed, limits, cap, size);
    REQUIRE(rebound);
    REQUIRE(*rebound == *saved);
    auto wrong = *resumed;
    wrong.intervals.pop_back();
    const auto bad = critical_chunk(points, wrong, limits, cap, size);
    REQUIRE_FALSE(bad);
    REQUIRE(bad.error().code == Code::InvalidInput);
    const auto denied = critical_chunk(points, *resumed, limits, cap, size - 1);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
    const auto short_read = restore_critical_chunk(*saved, points, limits, cap, size - 1);
    REQUIRE_FALSE(short_read);
    REQUIRE(short_read.error().code == Code::ResourceExceeded);
}
TEST_CASE("Critical chunk rejects mismatches even under a recomputed checksum", "[eigen][J1-D08]") {
    auto points = scan({6, 9, 10, 12, 14, 15, 18});
    auto prefix = critical_intervals(points, limits);
    REQUIRE(prefix);
    auto block = critical_chunk(points, *prefix, limits, cap, bytes);
    REQUIRE(block);
    Code expected = Code::CheckpointCorrupt;
    auto budget = cap;
    std::stop_source stop;
    bool rehash = true;
    SECTION("shape") {
        ++block->shape[0];
    }
    SECTION("dtype") {
        block->dtype = ChunkType::I64;
    }
    SECTION("name") {
        block->name = "other";
    }
    SECTION("checksum") {
        block->sha256[1] ^= 1;
        rehash = false;
    }
    SECTION("version") {
        block->bytes[0] = 2;
        expected = Code::CheckpointIncompatible;
    }
    SECTION("untrusted point count") {
        std::fill_n(block->bytes.begin() + 8, 8, 255);
    }
    SECTION("extra zero word") {
        block->bytes.resize(block->bytes.size() + 8);
        ++block->shape[0];
    }
    SECTION("missing final word") {
        block->bytes.resize(block->bytes.size() - 8);
        --block->shape[0];
    }
    SECTION("changed growth error") {
        points[1].roots[0].uncertainty = Q(1) / 10001;
    }
    SECTION("changed principal frequency") {
        points[2].roots[1].rates.principal->angular_frequency = {1, 1};
    }
    SECTION("changed mode link") {
        std::swap(points[1].from_parent[0].group.observed, points[1].from_parent[1].group.observed);
    }
    SECTION("unconfirmed link") {
        points[2].from_parent[1].confirmed = false;
    }
    SECTION("changed branch") {
        for (auto& p : points)
            ++p.trial.branch;
    }
    SECTION("action limit") {
        budget.actions = 0;
        expected = Code::ResourceExceeded;
    }
    SECTION("byte limit") {
        budget.bytes = block->bytes.size();
        expected = Code::ResourceExceeded;
    }
    SECTION("numeric limit") {
        budget.integer_bits = 6;
        expected = Code::ResourceExceeded;
    }
    SECTION("cancel") {
        stop.request_stop();
        expected = Code::Cancelled;
    }
    if (rehash)
        digest(*block);
    auto restored = restore_critical_chunk(*block, points, limits, budget, bytes, stop.get_token());
    REQUIRE_FALSE(restored);
    REQUIRE(restored.error().code == expected);
}
TEST_CASE("Critical chunk pads all final word lengths with only zero bytes", "[eigen][J1-D08]") {
    auto points = scan({6});
    // With a single point, each root ends in eligible=1, decaying=0.
    // The final sign is followed by three more zero words: no links,
    // uninterrupted scan and no intervals. Vary one decimal digit each time.
    Q uncertainty = Q(1) / 10000;
    std::array<bool, 8> seen{};
    for (unsigned k = 0; k < 8; ++k) {
        points.front().roots[0].uncertainty = uncertainty;
        uncertainty /= 10;
        const auto prefix = critical_intervals(points, limits);
        REQUIRE(prefix);
        auto block = critical_chunk(points, *prefix, limits, cap, bytes);
        REQUIRE(block);
        REQUIRE(restore_critical_chunk(*block, points, limits, cap, bytes));
        const auto last =
            std::find_if(block->bytes.rbegin(), block->bytes.rend(), [](auto x) { return x != 0; });
        const auto zeros = last - block->bytes.rbegin();
        REQUIRE(zeros >= 39);
        REQUIRE(zeros < 47);
        seen.at(static_cast<std::size_t>(zeros - 39)) = true;
        if (zeros > 39) {
            block->bytes.back() = 1;
            digest(*block);
            const auto bad = restore_critical_chunk(*block, points, limits, cap, bytes);
            REQUIRE_FALSE(bad);
            REQUIRE(bad.error().code == Code::CheckpointCorrupt);
        }
    }
    for (bool present : seen)
        REQUIRE(present);
}

TEST_CASE("Flutter budget is tied to a single queue and all retained observations",
          "[J1-D08][N4-08][IO4-06]") {
    constexpr ManifestLimits manifest{
        {100000, 64, 10000, 10000, 4096, 128, 100000, Admission::EstimateAdmission, 1ULL << 30},
        1ULL << 25,
        10,
        3,
        bytes,
        4 * bytes};
    Fingerprints ids{};
    auto search = manufactured_search();
    auto queue = FlutterQueue::make(search, limits);
    REQUIRE(queue);
    const auto trial = queue->next();
    REQUIRE(trial);
    REQUIRE(*trial);
    REQUIRE(queue->submit(**trial, FlutterReport::Seed));
    const auto schedule = flutter_queue_chunk(*queue, cap, bytes);
    REQUIRE(schedule);
    const auto points = scan({6});
    const auto result = critical_intervals(points, limits);
    REQUIRE(result);
    const auto observations = critical_chunk(points, *result, limits, cap, bytes);
    REQUIRE(observations);
    std::array state{*schedule, *observations};
    constexpr ExecutionLimit policy{60000000000ULL, 8};
    auto start = ExecutionBudget::Clock::now() - std::chrono::seconds(5);
    auto budget = ExecutionBudget::start(start, policy);
    REQUIRE(budget);
    REQUIRE(budget->begin_iteration({}));
    auto saved = flutter_execution_chunks(ids, state, manifest, *budget);
    REQUIRE(saved);
    std::ranges::reverse(state);
    const auto now = ExecutionBudget::Clock::now();
    auto resumed =
        resume_flutter_execution(ids, state, manifest, *saved, now, {120000000000ULL, 12});
    REQUIRE(resumed);
    auto record = resumed->inspect({});
    REQUIRE(record);
    REQUIRE(record->spent.nanoseconds >= 5000000000ULL);
    REQUIRE(record->limit.nanoseconds == policy.nanoseconds);
    REQUIRE(record->spent.iterations == 1);
    REQUIRE(record->limit.iterations == policy.iterations);
    REQUIRE_FALSE(resumed->inspect({}, now + std::chrono::seconds(55)));
    auto tight =
        resume_flutter_execution(ids, state, manifest, *saved, now, {policy.nanoseconds, 1});
    REQUIRE(tight);
    REQUIRE_FALSE(tight->begin_iteration({}));
    auto host = resume_flutter_execution(ids, state, manifest, *saved, now, policy, 1000000000ULL);
    REQUIRE(host);
    REQUIRE_FALSE(host->inspect({}, now + std::chrono::seconds(1)));
    auto changed = ids;
    changed[4][0] = 1;
    REQUIRE_FALSE(resume_flutter_execution(changed, state, manifest, *saved, now, policy));
    auto short_cap = manifest;
    short_cap.chunks = 3;
    REQUIRE_FALSE(flutter_execution_chunks(ids, state, short_cap, *budget));
    std::stop_source cancelled;
    cancelled.request_stop();
    REQUIRE_FALSE(resume_flutter_execution(ids, state, manifest, *saved, now, policy, {},
                                           cancelled.get_token()));
    REQUIRE_FALSE(flutter_execution_chunks(ids, std::span(state).first(1), manifest, *budget));
    for (auto& item : state) {
        auto copy = item;
        item.bytes.back() ^= 1;
        digest(item);
        auto mismatch = resume_flutter_execution(ids, state, manifest, *saved, now, policy);
        REQUIRE_FALSE(mismatch);
        REQUIRE(mismatch.error().code == Code::CheckpointCorrupt);
        item = std::move(copy);
    }
}
// The payload below is specific to the two analytic oscillators. Only the
// queue, interval codec and checkpoint container are production components.
TEST_CASE("New process restores both rotating modes from the selected checkpoint",
          "[.flutter-process][J1-D08][IO4-06]") {
    namespace disk = uvlas::io::checkpoint_detail;
    const auto root = std::filesystem::current_path();
    constexpr ManifestLimits manifest{
        {100000, 64, 10000, 10000, 4096, 128, 100000, Admission::EstimateAdmission, 1ULL << 30},
        1ULL << 25,
        10,
        3,
        bytes,
        4 * bytes};
    constexpr disk::DirectoryLimits plan{manifest, 32, 32, 1ULL << 26, 1ULL << 26};
    Fingerprints ids{};
    for (std::size_t i = 0; i < ids.size(); ++i)
        ids[i].fill(static_cast<unsigned char>(i + 1));
    const auto validated = ExecutionBudget::Clock::now();
    constexpr ExecutionLimit policy{60000000000ULL, 13};
    auto budget = ExecutionBudget::start(validated, policy);
    REQUIRE(budget);
    auto search = manufactured_search();
    auto queue = FlutterQueue::make(search, limits);
    REQUIRE(queue);
    std::vector<GrowthPoint> points;
    Basis prior{};
    CheckpointChunk samples{"oscillators", ChunkType::F64, {0, 9}, {}, {}};
    auto save = [&](std::uint64_t number) {
        auto schedule = flutter_queue_chunk(*queue, cap, bytes);
        REQUIRE(schedule);
        digest(samples);
        std::vector<CheckpointChunk> blocks{*schedule, samples};
        if (!points.empty()) {
            auto result = critical_intervals(points, limits);
            REQUIRE(result);
            if (points.size() == 13) {
                REQUIRE(result->intervals.size() == 2);
                REQUIRE(result->intervals[0].lower.speed == 9);
                REQUIRE(result->intervals[0].upper.speed == 11);
                REQUIRE(result->intervals[1].lower.speed == 13);
                REQUIRE(result->intervals[1].upper.speed == 15);
            }
            auto encoded = critical_chunk(points, *result, limits, cap, bytes);
            REQUIRE(encoded);
            blocks.push_back(std::move(*encoded));
        }
        // Also compare a deterministic terminal snapshot. Wall time differs
        // between runs and is checked separately on each actual restart.
        if (points.size() == 13)
            REQUIRE(disk::commit(root, number == 100 ? 101 : 14, ids, blocks, plan));
        auto record = flutter_execution_chunks(ids, blocks, manifest, *budget);
        REQUIRE(record);
        blocks.push_back(std::move(record->budget));
        blocks.push_back(std::move(record->binding));
        REQUIRE(disk::commit(root, number, ids, blocks, plan));
    };
    std::ifstream restart(root / "restart");
    const bool continuing = restart.is_open();
    if (continuing) {
        std::size_t n{};
        REQUIRE(restart >> n);
        REQUIRE(n <= 13);
        auto loaded = disk::acquire_selected(root / ("checkpoint-" + std::to_string(n)), ids, plan);
        REQUIRE(loaded);
        REQUIRE(loaded->saved.number == n);
        auto block = [&](std::string_view name) -> const CheckpointChunk& {
            auto i = std::ranges::find(loaded->chunks, name, &CheckpointChunk::name);
            REQUIRE(i != loaded->chunks.end());
            return *i;
        };
        ExecutionChunks record{block("resume-budget-v1"), block("execution_binding_v1")};
        std::erase_if(loaded->chunks, [&](const auto& chunk) {
            return chunk.name == record.budget.name || chunk.name == record.binding.name;
        });
        budget = resume_flutter_execution(ids, loaded->chunks, manifest, record, validated, policy);
        REQUIRE(budget);
        const auto consumed = budget->inspect({});
        REQUIRE(consumed);
        REQUIRE(consumed->spent.iterations == n);
        samples = block("oscillators");
        REQUIRE(samples.dtype == ChunkType::F64);
        REQUIRE(samples.shape == std::vector<std::int64_t>{static_cast<std::int64_t>(n), 9});
        REQUIRE(samples.bytes.size() == n * 72);
        std::size_t cursor = 0;
        auto read = [&] {
            std::uint64_t v = 0;
            for (unsigned k = 0; k < 64; k += 8)
                v |= static_cast<std::uint64_t>(samples.bytes.at(cursor++)) << k;
            return std::bit_cast<double>(v);
        };
        std::vector<FlutterTrial> keys;
        for (std::size_t i = 0; i < n; ++i) {
            const Q speed(read());
            REQUIRE(speed == 6 + i);
            FlutterTrial trial{{}, {}, search.step, 1, i + 1, i, {}, speed};
            if (i)
                trial.from = points.back().trial.speed;
            keys.push_back(trial);
            GrowthPoint point{trial, {}, {}};
            Basis current{};
            for (auto& axis : current) {
                const Multiplier z{{read(), 0}, {read(), 0}};
                auto rates = multiplier_rates(z, trial.step);
                REQUIRE(rates);
                point.roots.push_back({std::move(*rates), Q(1) / 10000, true});
                for (auto& value : axis)
                    value.real.hi = read();
            }
            if (i)
                match(point, prior, current);
            prior = current;
            points.push_back(std::move(point));
        }
        queue = resume_flutter_queue(search, limits, keys, block("flutter_queue_v1"), cap, bytes);
        REQUIRE(queue);
        if (n)
            REQUIRE(
                restore_critical_chunk(block("flutter_critical_v1"), points, limits, cap, bytes));
    } else
        save(0);
    std::ofstream visited(root / "visited");
    auto put = [&](double x) {
        auto v = std::bit_cast<std::uint64_t>(x);
        for (unsigned k = 0; k < 64; k += 8)
            samples.bytes.push_back(static_cast<unsigned char>((v >> k) & 255U));
    };
    for (;;) {
        auto request = queue->next();
        REQUIRE(request);
        if (!*request)
            break;
        const auto& trial = **request;
        REQUIRE(budget->begin_iteration({}));
        visited << trial.speed << '\n';
        REQUIRE(visited);
        std::array<Multiplier, 2> roots{};
        points.push_back(evaluate(trial, prior, &roots));
        put(trial.speed.convert_to<double>());
        for (std::size_t i = 0; i < 2; ++i) {
            put(roots[i].real.hi);
            put(roots[i].imag.hi);
            for (auto& v : prior[i])
                put(v.real.hi);
        }
        ++samples.shape[0];
        REQUIRE(queue->submit(trial, trial.from ? FlutterReport::Corrected : FlutterReport::Seed));
        if (!continuing)
            save(points.size());
    }
    REQUIRE(points.size() == 13);
    auto spent = budget->inspect({});
    REQUIRE(spent);
    REQUIRE(spent->spent.iterations == 13);
    REQUIRE_FALSE(budget->begin_iteration({}));
    if (continuing)
        save(100);
}
} // namespace
