#include "app/catalog.hpp"
#include "io/branch_metric.hpp"
#include "io/checkpoint_fields.hpp"
#include "io/flutter_queue.hpp"
#include "io/flutter_queue_chunk.hpp"
#include "io/reference_native.hpp"
#include "io/static_files.hpp"

#include <boost/hash2/sha2.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
TEST_CASE("Only the complete static input can move between owners", "[CS-03]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<StaticInput>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<StaticInput>);
    STATIC_REQUIRE(
        std::is_same_v<decltype(std::declval<StaticInput&>().plate()), const PreparedStaticPlate&>);
    STATIC_REQUIRE(
        std::is_same_v<decltype(std::declval<StaticInput&>().catalog()), const FieldCatalog&>);
    STATIC_REQUIRE(
        std::is_same_v<decltype(std::declval<StaticInput&>().numerics()), const StaticNumerics&>);
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
constexpr TokenLimits tokens{4096, 4096, 16, 1000000};
constexpr CatalogLimits limits{tokens, 128, 1000000, 10000, 10000, 10000, 2048, 1000000};
constexpr StaticPlateLimits cap{{tokens, 10000, 2048, 1000000, 100000000, 10000000, 10000000, 512},
                                {tokens, {16384, 100000}, 100000},
                                1000000};
namespace pg = uvlas::structure;
constexpr pg::PgTraceLimits trace{10000, 1000000, 10'000'000'000, 2'000'000'000, 32768};
constexpr pg::PgTransformLimits gram{1'000'000'000, 200'000'000'000};
constexpr PlatePreparationLimits prep{{21, 933, 10000000, 1000000, 2000000000},
                                      {4, 4, 1000000000, 128, 4},
                                      {100, 1000, 1000, 10000, 1000000, 4096, 128},
                                      gram,
                                      gram,
                                      224,
                                      256,
                                      192,
                                      trace,
                                      {trace, 1, 1, 1024, 1024, 1000000},
                                      1000000,
                                      100000};
constexpr InputLimits doc{
    1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000};
constexpr StaticInputLimits config{{0}, {99}, doc, doc, limits, cap, prep, 500000000};
TEST_CASE("Branch metric weights the physical reduced columns and exact speed",
          "[CS-02][FD-10][J1-D08][IO4-01]") {
    const auto point = [](std::string suffix, std::uint64_t branch = 1) {
        const auto root = std::filesystem::path(UVLAS_PLATE_INPUTS);
        const auto label = "solve-flutter-metric" + suffix + "-free-zero";
        const auto source = uvlas::app::load_case(root / (label + ".json"));
        REQUIRE(source);
        const auto& host = uvlas::app::acquisition;
        const StaticFileLimits files{
            {{1}, {2}, host.input, host.input, host.catalog, cap, prep, 500000000},
            host.manifest,
            host.manifest,
            host.manifest,
            256 * 1024};
        return prepare_flutter_point(*source, root / (label + ".si"), files, branch, 6);
    };
    constexpr ExactLimits each{16384, 100000};
    SECTION("the Case must agree with Numerics even for a dependent state") {
        for (auto suffix : {"-mismatch", "-eliminated"}) {
            auto input = point(suffix);
            REQUIRE(input);
            auto wrong = BranchMetric::prepare(*input, each);
            REQUIRE_FALSE(wrong);
            REQUIRE(wrong.error().code == Code::InvalidInput);
            REQUIRE(std::string_view(wrong.error().operation.data()) == "flutter.metric_scale");
        }
    }
    SECTION("orientation, two-word cancellation and finite range") {
        auto input = point("");
        REQUIRE(input);
        auto metric = BranchMetric::prepare(*input, each);
        if (!metric)
            FAIL(metric.error().operation.data()
                 << " code " << static_cast<int>(metric.error().code));
        constexpr std::size_t shell = 3 * 72;
        constexpr std::size_t n = shell + 3 * 2 * 3;
        REQUIRE(metric->order() == n);
        std::vector<double> x(n), y(n), low(n);
        for (std::size_t i = 0; i < n; ++i) {
            x[i] = static_cast<double>((i < shell ? 2 : 9) + i % 3);
            y[i] = 2 * x[i];
        }
        const auto forward = metric->product({x, low, 13}, {y, low, -13});
        REQUIRE(forward);
        REQUIRE(*forward == 2 * n - 1);
        auto other = point("", 2);
        REQUIRE(other);
        auto second = BranchMetric::prepare(*other, each);
        REQUIRE(second);
        const auto weighted = second->product({x, low, 13}, {y, low, -13});
        REQUIRE(weighted);
        REQUIRE(*weighted == Rational(2 * n) - Rational(1, 4));
        std::ranges::fill(x, 0.);
        std::ranges::fill(y, 0.);
        x[0] = 2.;
        y[0] = -2.;
        low[0] = 0x1p-98;
        std::vector<double> zero(n);
        const auto reverse = metric->product({x, low, 13}, {y, zero, 13});
        REQUIRE(reverse);
        REQUIRE(*reverse == -Rational(1, boost::multiprecision::cpp_int(1) << 99));
        const auto orthogonal = metric->product({x, zero, 13}, {y, zero, 13});
        REQUIRE(orthogonal);
        REQUIRE(*orthogonal == 0);
        for (double value : {0x1p-600, 0x1p+600}) {
            x[0] = value;
            auto square = metric->product({x, zero, 0}, {x, zero, 0});
            REQUIRE(square);
            REQUIRE(*square == Rational(value) * Rational(value) / 4);
        }
        std::stop_source cancel;
        cancel.request_stop();
        const BranchDirection full{x, zero, 0};
        const auto stopped = metric->product(full, full, cancel.get_token());
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == Code::Cancelled);
        REQUIRE_FALSE(metric->product({x, {}, 0}, full));
        REQUIRE_FALSE(BranchMetric::prepare(*input, {16384, 1}));
        x[0] = std::numeric_limits<double>::infinity();
        const auto invalid = metric->product(full, full);
        REQUIRE_FALSE(invalid);
        REQUIRE(invalid.error().code == Code::Nonfinite);
    }
}
TEST_CASE("Flutter queue advances only by corrected same-branch steps", "[CS-02][IO4-01][J1-D08]") {
    const auto root = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const auto source = uvlas::app::load_case(root / "solve-flutter-visit-free-zero.json");
    REQUIRE(source);
    const auto& host = uvlas::app::acquisition;
    const StaticFileLimits files{
        {{1}, {2}, host.input, host.input, host.catalog, cap, prep, 500000000},
        host.manifest,
        host.manifest,
        host.manifest,
        256 * 1024};
    auto search = prepare_flutter_search(*source, root / "solve-flutter-visit-free-zero.si", files);
    REQUIRE(search);
    constexpr FlutterQueueLimits allowed{256, 32, 100};
    using R = FlutterReport;
    using S = FlutterState;
    auto run = [&](FlutterQueue& queue, std::uint64_t branch, const Rational& speed, R report) {
        const auto next = queue.next();
        REQUIRE(next);
        REQUIRE(next->has_value());
        const auto& request = **next;
        REQUIRE(request.branch == branch);
        REQUIRE(request.speed == speed);
        REQUIRE(queue.submit(request, report));
    };
    auto done = [](const FlutterQueue& queue) {
        const auto next = queue.next();
        REQUIRE(next);
        REQUIRE_FALSE(next->has_value());
    };
    constexpr uvlas::structure::PgTraceLimits codec{128, 1000, 1U << 24, 1000000, 256};
    constexpr std::uint64_t capacity = 8192;
    auto all_cuts = [&](const FlutterQueue& original) {
        const auto journal = original.journal();
        auto running = FlutterQueue::make(*search, allowed);
        REQUIRE(running);
        std::vector<FlutterTrial> spectra;
        for (std::size_t n = 0; n <= journal.size(); ++n) {
            CAPTURE(n);
            const std::optional<FlutterTrial> pending =
                n < journal.size() ? std::optional{journal[n].trial} : std::nullopt;
            auto restored = FlutterQueue::restore(*search, allowed, journal.first(n),
                                                  running->ranges(), spectra, pending);
            REQUIRE(restored);
            REQUIRE(restored->journal().size() == n);
            auto chunk = flutter_queue_chunk(*running, codec, capacity);
            REQUIRE(chunk);
            REQUIRE(chunk->dtype == ChunkType::U64);
            REQUIRE(chunk->name == "flutter_queue_v1");
            auto loaded = resume_flutter_queue(*search, allowed, spectra, *chunk, codec, capacity);
            REQUIRE(loaded);
            auto again = flutter_queue_chunk(*loaded, codec, chunk->bytes.size());
            REQUIRE(again);
            REQUIRE(*again == *chunk);
            restored = std::move(loaded);
            for (const auto& entry : journal.subspan(n)) {
                auto trial = restored->next();
                REQUIRE(trial);
                REQUIRE(*trial == entry.trial);
                REQUIRE(restored->submit(entry.trial, entry.report));
            }
            done(*restored);
            REQUIRE(restored->journal().size() == journal.size());
            REQUIRE(restored->ranges().size() == original.ranges().size());
            for (std::size_t i = 0; i < original.ranges().size(); ++i) {
                const auto& a = original.ranges()[i];
                const auto& b = restored->ranges()[i];
                REQUIRE(a.branch == b.branch);
                REQUIRE(a.parent == b.parent);
                REQUIRE(a.accepted == b.accepted);
                REQUIRE(a.state == b.state);
            }
            if (n < journal.size())
                REQUIRE(running->submit(journal[n].trial, journal[n].report));
            if (n < journal.size() &&
                (journal[n].report == R::Seed || journal[n].report == R::Corrected))
                spectra.push_back(journal[n].trial);
        }
    };
    SECTION("checkpoint replay checks shape, canonical encoding and semantics after rehash") {
        auto q = FlutterQueue::make(*search, allowed);
        REQUIRE(q);
        run(*q, 2, 6, R::Seed);
        const std::array keys{q->journal().front().trial};
        const auto encoded = flutter_queue_chunk(*q, codec, capacity);
        REQUIRE(encoded);
        const auto& good = *encoded;
        auto hash = [](CheckpointChunk& chunk) {
            boost::hash2::sha2_256 h;
            h.update(chunk.bytes.data(), chunk.bytes.size());
            std::ranges::copy(h.result(), chunk.sha256.begin());
        };
        auto reject = [&](const CheckpointChunk& bad, Code expected = Code::CheckpointCorrupt) {
            auto restored = resume_flutter_queue(*search, allowed, keys, bad, codec, capacity);
            REQUIRE_FALSE(restored);
            REQUIRE(restored.error().code == expected);
        };
        auto bad = good;
        bad.bytes[0] ^= 1;
        reject(bad);
        hash(bad);
        reject(bad, Code::CheckpointIncompatible);
        bad = good;
        ++bad.shape.front();
        reject(bad);
        bad = good;
        bad.bytes.resize(bad.bytes.size() + 8, 0);
        ++bad.shape.front();
        hash(bad);
        reject(bad);
        bad = good;
        bad.bytes.resize(bad.bytes.size() - 8);
        --bad.shape.front();
        hash(bad);
        reject(bad);
        bad = good;
        bad.bytes[16] = '-';
        hash(bad);
        reject(bad);
        // version, step (one digit per integer), count, report, branch.
        REQUIRE(numerator(search->step) < 10);
        REQUIRE(denominator(search->step) < 10);
        REQUIRE(good.bytes.at(34) == 0);
        REQUIRE(good.bytes.at(42) == 2);
        for (auto offset : {34U, 42U, 50U, 58U, 66U}) {
            bad = good;
            bad.bytes[offset] = 42;
            hash(bad);
            reject(bad);
        }
        bad = good;
        bad.bytes.at(26) = 255;
        hash(bad);
        reject(bad, Code::ResourceExceeded);
        REQUIRE_FALSE(flutter_queue_chunk(*q, codec, good.bytes.size() - 1));
        REQUIRE_FALSE(
            resume_flutter_queue(*search, allowed, keys, good, codec, good.bytes.size() - 1));
        std::stop_source cancel;
        cancel.request_stop();
        REQUIRE_FALSE(flutter_queue_chunk(*q, codec, capacity, cancel.get_token()));
        REQUIRE_FALSE(resume_flutter_queue(*search, allowed, keys, good, codec, capacity,
                                           cancel.get_token()));
        auto& relocated = *search;
        relocated.source.digest[0] ^= 1;
        auto moved = keys;
        moved.front().source = relocated.source.digest;
        auto rebound = resume_flutter_queue(relocated, allowed, moved, good, codec, capacity);
        REQUIRE(rebound);
        REQUIRE(rebound->journal().front().trial.source == relocated.source.digest);
        REQUIRE_FALSE(resume_flutter_queue(relocated, allowed, keys, good, codec, capacity));
    }
    SECTION("queue replay rejects a missing or stale spectrum and a changed next trial") {
        auto q = FlutterQueue::make(*search, allowed);
        REQUIRE(q);
        run(*q, 2, 6, R::Seed);
        run(*q, 1, 6, R::Seed);
        const auto pending = q->next();
        REQUIRE(pending);
        REQUIRE(*pending);
        std::vector keys{q->journal()[0].trial, q->journal()[1].trial};
        auto restore = [&] {
            return FlutterQueue::restore(*search, allowed, q->journal(), q->ranges(), keys,
                                         *pending);
        };
        REQUIRE(restore());
        std::vector ranges(q->ranges().begin(), q->ranges().end());
        ranges.back().state = S::Rejected;
        REQUIRE_FALSE(
            FlutterQueue::restore(*search, allowed, q->journal(), ranges, keys, *pending));
        ranges.pop_back();
        REQUIRE_FALSE(
            FlutterQueue::restore(*search, allowed, q->journal(), ranges, keys, *pending));
        std::swap(keys.front(), keys.back());
        auto swapped = restore();
        REQUIRE_FALSE(swapped);
        REQUIRE(swapped.error().code == Code::CheckpointCorrupt);
        std::swap(keys.front(), keys.back());
        keys.front().requirements[0] ^= 1;
        auto stale = restore();
        REQUIRE_FALSE(stale);
        REQUIRE(stale.error().code == Code::CheckpointIncompatible);
        keys.front().requirements[0] ^= 1;
        auto wrong = *pending;
        wrong->speed += Rational(1, boost::multiprecision::cpp_int(1) << 80);
        REQUIRE_FALSE(
            FlutterQueue::restore(*search, allowed, q->journal(), q->ranges(), keys, wrong));
        REQUIRE_FALSE(FlutterQueue::restore(*search, allowed, q->journal(), q->ranges(), keys, {}));
        auto short_log = q->journal().first(1);
        REQUIRE_FALSE(
            FlutterQueue::restore(*search, allowed, short_log, q->ranges(), keys, keys.back()));
        std::vector log(q->journal().begin(), q->journal().end());
        log[1].report = R::Corrected;
        REQUIRE_FALSE(FlutterQueue::restore(*search, allowed, log, q->ranges(), keys, *pending));
        log[1] = log[0];
        REQUIRE_FALSE(FlutterQueue::restore(*search, allowed, log, q->ranges(), keys, *pending));
        auto tiny =
            FlutterQueue::restore(*search, {256, 32, 1}, q->journal(), q->ranges(), keys, *pending);
        REQUIRE_FALSE(tiny);
        REQUIRE(tiny.error().code == Code::ResourceExceeded);
        std::stop_source cancel;
        cancel.request_stop();
        auto halted = FlutterQueue::restore(*search, allowed, q->journal(), q->ranges(), keys,
                                            *pending, cancel.get_token());
        REQUIRE_FALSE(halted);
        REQUIRE(halted.error().code == Code::Cancelled);
        keys.pop_back();
        REQUIRE_FALSE(restore());
        const auto unchanged = q->next();
        REQUIRE(unchanged);
        REQUIRE(*unchanged == *pending);
    }
    SECTION(
        "overlap is a union, equal speeds remain separate across branches, global cap applies") {
        const auto size = search->intervals.size();
        auto q = FlutterQueue::make(*search, allowed);
        REQUIRE(q);
        REQUIRE(q->ranges().size() == 2);
        REQUIRE(q->ranges()[0].interval.lower == 6);
        REQUIRE(q->ranges()[0].interval.upper == 9);
        REQUIRE(search->intervals.size() == size);
        run(*q, 2, 6, R::Seed);
        run(*q, 1, 6, R::Seed);
        run(*q, 2, 7, R::Corrected);
        run(*q, 1, 7, R::Corrected);
        run(*q, 2, 8, R::Corrected);
        done(*q);
        all_cuts(*q);
        REQUIRE(q->journal().size() == 5);
        REQUIRE(q->ranges()[0].lower() == 8);
        REQUIRE(q->ranges()[1].lower() == 7);
        for (const auto& range : q->ranges())
            REQUIRE(range.state == S::PointLimit);
    }
    search->covered_branches = {1};
    auto& sweep = *search->branches[0].sweep;
    SECTION("wrong identity, branch, parent, independent endpoint and duplicate reports cannot "
            "commit") {
        auto q = FlutterQueue::make(*search, allowed);
        REQUIRE(q);
        run(*q, 1, 6, R::Seed);
        const auto pending = q->next();
        REQUIRE(pending);
        REQUIRE(pending->has_value());
        const auto& item = **pending;
        for (unsigned i = 0; i < 8; ++i) {
            auto wrong = item;
            switch (i) {
            case 0:
                wrong.source[0] ^= 1;
                break;
            case 1:
                wrong.requirements[0] ^= 1;
                break;
            case 2:
                wrong.step += 1;
                break;
            case 3:
                wrong.branch = 2;
                break;
            case 4:
                wrong.attempt += 1;
                break;
            case 5:
                wrong.parent = 0;
                break;
            case 6:
                wrong.from.reset();
                break;
            default:
                wrong.speed = 9;
                break;
            }
            auto result = q->submit(wrong, R::Corrected);
            REQUIRE_FALSE(result);
            REQUIRE(result.error().code == Code::StaleGeneration);
        }
        REQUIRE_FALSE(q->submit(item, R::Seed));
        std::stop_source cancel;
        cancel.request_stop();
        REQUIRE_FALSE(q->submit(item, R::Corrected, cancel.get_token()));
        REQUIRE(q->journal().size() == 1);
        REQUIRE(q->ranges()[0].lower() == 6);
        REQUIRE(q->submit(item, R::Corrected));
        REQUIRE_FALSE(q->submit(item, R::Corrected));
        run(*q, 1, 8, R::Corrected);
        run(*q, 1, 9, R::Corrected);
        done(*q);
        REQUIRE(q->ranges()[0].state == S::ReachedUpper);
        REQUIRE(q->journal().back().trial.parent == 3);
    }
    SECTION("branch cap and a new seed across a gap") {
        search->intervals = {{9, 10}, {6, 7}};
        sweep.maximum_points = 3;
        auto q = FlutterQueue::make(*search, allowed);
        REQUIRE(q);
        run(*q, 1, 6, R::Seed);
        run(*q, 1, 7, R::Corrected);
        run(*q, 1, 9, R::Seed);
        done(*q);
        REQUIRE(q->journal().back().trial.parent == 0);
        REQUIRE(q->ranges()[0].state == S::ReachedUpper);
        REQUIRE(q->ranges()[1].state == S::PointLimit);
    }
    SECTION("a fold, ambiguous branch and rejected seed remain unresolved") {
        for (auto report : {R::LimitPoint, R::AmbiguousBranch, R::Rejected}) {
            for (bool enable : {true, false}) {
                sweep.enable_at_limit = enable;
                auto q = FlutterQueue::make(*search, allowed);
                REQUIRE(q);
                if (report == R::Rejected)
                    run(*q, 1, 6, report);
                else {
                    run(*q, 1, 6, R::Seed);
                    run(*q, 1, 7, report);
                }
                done(*q);
                const auto expected = report == R::Rejected          ? S::Rejected
                                      : report == R::AmbiguousBranch ? S::AmbiguousBranch
                                      : enable                       ? S::NeedsArclength
                                                                     : S::LimitPoint;
                REQUIRE(q->ranges()[0].state == expected);
                REQUIRE(q->ranges()[0].lower() == 6);
            }
        }
    }
    SECTION("an inadmissible tail is not rounded into coverage") {
        search->intervals = {{6, Rational(29, 4)}};
        auto q = FlutterQueue::make(*search, allowed);
        REQUIRE(q);
        run(*q, 1, 6, R::Seed);
        done(*q);
        REQUIRE(q->ranges()[0].state == S::NoIncrement);
        sweep.initial = sweep.maximum = 2;
        search->intervals = {{6, Rational(17, 2)}};
        q = FlutterQueue::make(*search, allowed);
        REQUIRE(q);
        run(*q, 1, 6, R::Seed);
        run(*q, 1, Rational(15, 2), R::Corrected);
        run(*q, 1, Rational(17, 2), R::Corrected);
        done(*q);
        REQUIRE(q->ranges()[0].state == S::ReachedUpper);
    }
    SECTION("failed corrector leaves the parent unchanged and spends both retry budgets") {
        sweep.minimum = Rational(1, 8);
        for (bool global : {true, false}) {
            sweep.maximum_retries = global ? 2 : 1;
            search->maximum_retries = global ? 1 : 2;
            auto q = FlutterQueue::make(*search, allowed);
            REQUIRE(q);
            run(*q, 1, 6, R::Seed);
            run(*q, 1, 7, R::Reduce);
            run(*q, 1, Rational(13, 2), R::Reduce);
            done(*q);
            all_cuts(*q);
            REQUIRE(q->ranges()[0].state == S::RetryLimit);
            REQUIRE(q->ranges()[0].parent == 1);
            REQUIRE(q->journal().back().trial.parent == 1);
            REQUIRE(q->ranges()[0].lower() == 6);
        }
    }
    SECTION("a successful retry advances from the original parent") {
        search->intervals = {{6, 7}};
        sweep.minimum = Rational(1, 2);
        search->maximum_retries = sweep.maximum_retries = 1;
        auto q = FlutterQueue::make(*search, allowed);
        REQUIRE(q);
        run(*q, 1, 6, R::Seed);
        run(*q, 1, 7, R::Reduce);
        run(*q, 1, Rational(13, 2), R::Corrected);
        run(*q, 1, 7, R::Corrected);
        done(*q);
        all_cuts(*q);
        REQUIRE(q->journal()[2].trial.parent == 1);
        REQUIRE(q->journal()[3].trial.parent == 3);
        REQUIRE(q->ranges()[0].state == S::ReachedUpper);
    }
    SECTION("a generated key exceeding its bound cannot partially commit") {
        sweep.minimum = sweep.initial = Rational(1, 4);
        auto q = FlutterQueue::make(*search, {4, 32, 100});
        REQUIRE(q);
        const auto request = q->next();
        REQUIRE(request);
        REQUIRE(request->has_value());
        const auto result = q->submit(**request, R::Seed);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::ResourceExceeded);
        REQUIRE(q->journal().empty());
        REQUIRE_FALSE(q->ranges()[0].accepted);
        const auto retry = q->next();
        REQUIRE(retry);
        REQUIRE(*retry == *request);
    }
    SECTION("distinct exact keys with identical double values") {
        const Rational tiny(1, boost::multiprecision::cpp_int(1) << 100);
        search->intervals = {{6, 6 + 2 * tiny}};
        sweep.minimum = sweep.initial = sweep.maximum = tiny;
        auto q = FlutterQueue::make(*search, allowed);
        REQUIRE(q);
        run(*q, 1, 6, R::Seed);
        run(*q, 1, 6 + tiny, R::Corrected);
        run(*q, 1, 6 + 2 * tiny, R::Corrected);
        done(*q);
        REQUIRE(q->ranges()[0].state == S::ReachedUpper);
        REQUIRE_FALSE(FlutterQueue::make(*search, {64, 32, 100}));
    }
    SECTION("host limits and fixed seed policy cannot imply continuation") {
        REQUIRE_FALSE(FlutterQueue::make(*search, {256, 1, 100}));
        auto q = FlutterQueue::make(*search, {256, 32, 1});
        REQUIRE(q);
        run(*q, 1, 6, R::Seed);
        const auto result = q->next();
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::ResourceExceeded);
        REQUIRE(q->ranges()[0].state == S::Pending);
        search->branches[0].sweep.reset();
        const auto fixed = FlutterQueue::make(*search, allowed);
        REQUIRE_FALSE(fixed);
        REQUIRE(fixed.error().code == Code::Unsupported);
    }
}
std::string read(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    REQUIRE(in.good());
    return {std::istreambuf_iterator<char>(in), {}};
}
auto bytes(const std::string& s) {
    return std::as_bytes(std::span{s});
}
void rejects(const uvlas::numeric::Result<StaticInput>& r, Code expected) {
    REQUIRE_FALSE(r);
    REQUIRE(r.error().code == expected);
}
TEST_CASE("Static preparation owns one matched Case, SI identity and numerical policy",
          "[CS-03][IO4-01]") {
    using Clock = std::chrono::steady_clock;
    const auto root = std::filesystem::path(UVLAS_NUMERICS_INPUTS);
    auto model = read(root / "high.json");
    auto requirements = read(root / "high.si");
    auto exact = config;
    exact.case_document.source = model.size();
    exact.si_document.source = requirements.size();
    const auto begin = Clock::now();
    auto result = prepare_static_input(bytes(model), bytes(requirements), exact);
    const auto end = Clock::now();
    REQUIRE(result);
    model.assign(model.size(), 'x');
    requirements.assign(requirements.size(), 'x');
    const auto input = std::move(*result);
    REQUIRE(input.validated_at() >= begin);
    REQUIRE(input.validated_at() <= end);
    const auto& p = input.plate().input().data();
    const auto& n = input.numerics();
    REQUIRE(input.catalog().identity());
    REQUIRE(input.catalog().identity()->digest == p.source.digest);
    REQUIRE(n.source.digest == p.source.digest);
    REQUIRE(n.requirements.digest == p.requirements.digest);
    REQUIRE(n.source.source.value == 0);
    REQUIRE(n.requirements.source.value == 99);
    REQUIRE(n.source.bytes == model.size());
    REQUIRE(n.requirements.bytes == requirements.size());
    REQUIRE(n.primary.surface_degree == 36);
    REQUIRE(n.independent.thickness_points == 10);
    REQUIRE(n.maximum_iterations == 13);
    REQUIRE(n.maximum_line_searches == 7);
    REQUIRE(n.relative == Rational(5, 1000000000000000LL));
    REQUIRE_FALSE(input.plate().reference().empty());
}
TEST_CASE("Static preparation rejects stale SI bindings and invalid settings", "[CS-03][IO4-01]") {
    const auto root = std::filesystem::path(UVLAS_NUMERICS_INPUTS);
    for (auto name : {"negative", "equal"}) {
        CAPTURE(name);
        rejects(prepare_static_input(bytes(read(root / (std::string(name) + ".json"))),
                                     bytes(read(root / (std::string(name) + ".si"))), config),
                Code::InvalidInput);
    }
    const auto model = read(root / "high.json");
    const auto requirements = read(root / "high.si");
    auto same = config;
    same.si_id = same.case_id;
    rejects(prepare_static_input(bytes(model + " "), bytes(requirements), same),
            Code::InvalidInput);
    rejects(prepare_static_input(
                bytes(read(std::filesystem::path(UVLAS_R05_INPUTS) / "parametric/case.json")),
                bytes(requirements), config),
            Code::Unsupported);
    REQUIRE(prepare_static_input(bytes(model), bytes(requirements), same));
}
TEST_CASE("Cancellation and each independent resource limit leave no partial input",
          "[CS-03][IO4-01]") {
    const auto root = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const auto model = read(root / "solve-plus.json");
    const auto requirements = read(root / "solve-plus.si");
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    rejects(prepare_static_input({}, {}, config, stop.get_token()), Code::Cancelled);
    auto run = [&](const StaticInputLimits& c) {
        return prepare_static_input(bytes(model), bytes(requirements), c);
    };
    auto small = config;
    small.case_document.source = model.size() - 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.si_document.source = requirements.size() - 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.document_bytes = 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.catalog.quantities = 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.plate.match.rows = 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.plate.actions = 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.preparation.chart.sources = 0;
    rejects(run(small), Code::ResourceExceeded);
    REQUIRE(run(config));
}
namespace fs = std::filesystem;
struct Pair {
    fs::path root = fs::temp_directory_path() /
                    ("uvlas-pair-" +
                     std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::path model = root / u8"平板" / u8"試験 case.json";
    fs::path si = root / u8"要求.si";
    StaticFileLimits policy{config, {}, {}, {}, 4096};
    Pair() {
        REQUIRE(fs::create_directory(root));
        REQUIRE(fs::create_directory(model.parent_path()));
        auto source = fs::path(UVLAS_NUMERICS_INPUTS);
        REQUIRE(fs::copy_file(source / "high.json", model));
        REQUIRE(fs::copy_file(source / "high.si", si));
        const auto m = fs::file_size(model), s = fs::file_size(si);
        policy.path_bytes =
            (model.native().size() + si.native().size()) * sizeof(fs::path::value_type);
        policy.case_file = {m, m + 1, 2, m};
        policy.si_file = {s, s + 1, 2, s};
        policy.total = {m + s, m + s + 2, 4, m + s};
    }
    Pair(const Pair&) = delete;
    Pair& operator=(const Pair&) = delete;
    ~Pair() {
        std::error_code ec;
        fs::remove_all(root, ec);
    }
};
TEST_CASE("Host files use their own directories and preserve exact bytes after replacement",
          "[CS-03][IO4-01]") {
    Pair pair;
    auto model = read(pair.model);
    auto si = read(pair.si);
    auto memory = prepare_static_input(bytes(model), bytes(si), config);
    auto files = prepare_static_files(pair.model, pair.si, pair.policy);
    REQUIRE(memory);
    REQUIRE(files);
    fs::rename(pair.model, pair.root / "old");
    fs::rename(pair.si, pair.root / "old.si");
    std::ofstream(pair.model, std::ios::binary) << model << "\r\n";
    std::ofstream(pair.si, std::ios::binary) << si;
    const auto& actual = files->numerics();
    const auto& expected = memory->numerics();
    REQUIRE(actual.source.digest == expected.source.digest);
    REQUIRE(actual.requirements.digest == expected.requirements.digest);
    REQUIRE(actual.relative == expected.relative);
    auto more = pair.policy;
    more.case_file = more.total = {100000, 100100, 10, 100000};
    rejects(prepare_static_files(pair.model, pair.si, more), Code::InvalidInput);
}
TEST_CASE("Both native file identities are checked before any byte is read", "[IO4-01]") {
    Pair pair;
    auto blocked = pair.policy;
    blocked.path_bytes = 100000;
    blocked.total.reads = 0;
    auto alias = pair.root / "alias";
    fs::create_hard_link(pair.model, alias);
    for (const auto& name : {pair.model, alias, pair.root, pair.root / ".", pair.root / "missing",
                             pair.root / "bad:stream"}) {
        rejects(prepare_static_files(pair.model, name, blocked), Code::InvalidInput);
    }
    auto invalid = pair.si;
    invalid += fs::path::value_type{};
    invalid += "after";
    rejects(prepare_static_files(pair.model, invalid, blocked), Code::InvalidInput);
    rejects(prepare_static_files(pair.model, pair.si, blocked), Code::ResourceExceeded);
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    rejects(prepare_static_files({}, {}, blocked, stop.get_token()), Code::Cancelled);
    using namespace uvlas::io::reference_detail;
    Origin origin;
    DocumentBudget budget{1000000};
    auto before = pin_manifest(pair.si, origin, budget, {});
    const auto moved = pair.root / "moved";
    std::vector<std::byte> data;
    auto pool = pair.policy.total;
#ifdef __linux__
    fs::rename(pair.si, moved);
    fs::create_symlink(moved, pair.si);
    rejects(prepare_static_files(pair.model, pair.si, blocked), Code::InvalidInput);
    // An in-place change to the pinned object is visible even after a rename.
    std::ofstream(moved, std::ios::binary) << "new";
    REQUIRE_THROWS_AS(
        snapshot(origin.manifest, before, pair.policy.si_file, pool, budget, {}, data, nullptr),
        Stop);
#else
    std::error_code ec;
    fs::rename(pair.si, moved, ec);
    REQUIRE(ec);
    snapshot(origin.manifest, before, pair.policy.si_file, pool, budget, {}, data, nullptr);
    REQUIRE(data.size() == before.length);
#endif
}
TEST_CASE("File plans include the EOF probe, aggregate usage, paths and both input documents",
          "[IO4-01][N4-08]") {
    Pair pair;
    const auto check = [&](const StaticFileLimits& small) {
        rejects(prepare_static_files(pair.model, pair.si, small), Code::ResourceExceeded);
    };
    for (auto which :
         {&StaticFileLimits::case_file, &StaticFileLimits::si_file, &StaticFileLimits::total}) {
        for (auto field : {&FileLimits::bytes, &FileLimits::reads, &FileLimits::requested,
                           &FileLimits::hashed}) {
            auto small = pair.policy;
            --((small.*which).*field);
            check(small);
        }
    }
    auto small = pair.policy;
    --small.path_bytes;
    check(small);
    small = pair.policy;
    small.input.document_bytes = 1;
    check(small);
    small = pair.policy;
    small.input.si_document.source = small.si_file.bytes - 1;
    check(small);
    const auto model = read(pair.model);
    for (const auto key : {"source_bytes", "depth", "nodes", "members", "decoded_string_bytes",
                           "decimal_token_bytes", "total_text_bytes"}) {
        CAPTURE(key);
        auto text = model;
        auto row = std::string("\"maximum_") + key + "\":";
        auto pos = text.find(row);
        REQUIRE(pos != std::string::npos);
        text.replace(pos + row.size(), 7, "0");
        std::ofstream(pair.model, std::ios::binary) << text;
        check(pair.policy);
    }
    // Depth six admits the SI document but not the Case itself.
    auto nested = model;
    const std::string depth = "\"maximum_depth\":";
    auto depth_pos = nested.find(depth);
    REQUIRE(depth_pos != std::string::npos);
    nested.replace(depth_pos + depth.size(), 7, "6");
    std::ofstream(pair.model, std::ios::binary) << nested;
    check(pair.policy);
    // The Case fits its new cap. The larger SI document must fail at
    // acquisition, before the now-stale digest could obscure the shortage.
    auto text = model;
    const std::string row = "\"maximum_source_bytes\":";
    auto pos = text.find(row);
    REQUIRE(pos != std::string::npos);
    text.replace(pos + row.size(), 7, std::to_string(model.size()));
    std::ofstream(pair.model, std::ios::binary) << text;
    check(pair.policy);
}
StaticFileLimits reuse_limits(const Pair& pair) {
    auto result = pair.policy;
    result.case_file = {};
    result.input.case_document.parser_bytes = 0;
    result.path_bytes = pair.si.native().size() * sizeof(fs::path::value_type);
    result.total = result.si_file;
    return result;
}
TEST_CASE("Loaded file preparation pins identity, reuses the Case and reads only the supplied SI",
          "[IO4-01][CS-03]") {
    Pair pair;
    const auto alias = pair.root / "alias";
    fs::create_hard_link(pair.model, alias);
    DocumentBudget budget{config.document_bytes};
    std::optional<ReferenceIssue> issue;
    auto source = ReferenceInput::file(pair.model, config.case_id,
                                       {doc, limits, pair.policy.case_file}, budget, {}, issue);
    REQUIRE(source);
    const auto digest = source->catalog().identity()->digest;
    auto policy = reuse_limits(pair);
    auto one = prepare_static_files(*source, pair.si, policy);
    REQUIRE(one);
    // Alter the pinned object, then on Linux replace the original name too.
    {
        std::fstream file(pair.model, std::ios::binary | std::ios::in | std::ios::out);
        file.put('!');
        file.close();
        REQUIRE(file.good());
    }
    REQUIRE(read(pair.model).front() == '!');
#ifdef __linux__
    fs::rename(pair.model, pair.root / "moved");
    std::ofstream(pair.model, std::ios::binary) << "{}";
#endif
    auto blocked = policy;
    blocked.path_bytes = 100000;
    blocked.total.reads = 0;
    rejects(prepare_static_files(*source, alias, blocked), Code::InvalidInput);
    rejects(prepare_static_files(*source, pair.si, blocked), Code::ResourceExceeded);
    const auto si = read(pair.si);
    std::ofstream(pair.si, std::ios::binary) << "{}";
    rejects(prepare_static_files(*source, pair.si, policy), Code::InvalidInput);
    std::ofstream(pair.si, std::ios::binary) << si;
    auto two = prepare_static_files(*source, pair.si, policy);
    REQUIRE(two);
    REQUIRE(two->numerics().requirements.digest == one->numerics().requirements.digest);
    REQUIRE(two->numerics().source.digest == digest);
    REQUIRE(source->catalog().identity()->digest == digest);
    auto moved = std::move(*source);
    rejects(prepare_static_files(*source, pair.si, policy), Code::InvalidInput);
    REQUIRE(moved.check_origin(CaseUse::Resume));
}
TEST_CASE("A rootless memory Case can prepare independent owned results under new quotas",
          "[IO4-01][CS-03]") {
    Pair pair;
    auto owned = [&] {
        auto model = read(pair.model);
        DocumentBudget budget{config.document_bytes};
        std::optional<ReferenceIssue> issue;
        auto source =
            ReferenceInput::memory(bytes(model), {47}, {}, {doc, limits, {}}, budget, {}, issue);
        REQUIRE(source);
        model.assign(model.size(), 'x');
        REQUIRE(source->check_origin(CaseUse::Prepare));
        REQUIRE_FALSE(source->check_origin(CaseUse::Run));
        auto policy = reuse_limits(pair);
        rejects(prepare_static_files(*source, pair.si, policy), Code::InvalidInput);
        policy.input.case_id = {47};
        auto small = policy;
        small.input.case_document.source = model.size() - 1;
        rejects(prepare_static_files(*source, pair.si, small), Code::ResourceExceeded);
        small = policy;
        small.input.catalog.quantities = 0;
        rejects(prepare_static_files(*source, pair.si, small), Code::ResourceExceeded);
        small = policy;
        small.input.document_bytes = 0;
        rejects(prepare_static_files(*source, pair.si, small), Code::ResourceExceeded);
        small = policy;
        --small.path_bytes;
        rejects(prepare_static_files(*source, pair.si, small), Code::ResourceExceeded);
        std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
        stop.request_stop();
        rejects(prepare_static_files(*source, pair.si, policy, stop.get_token()), Code::Cancelled);
        auto result = prepare_static_files(*source, pair.si, policy);
        REQUIRE(result);
        REQUIRE(result->catalog().identity()->digest == source->catalog().identity()->digest);
        const auto a = result->catalog().quantities(), b = source->catalog().quantities();
        REQUIRE(a.size() == b.size());
        REQUIRE_FALSE(a.empty());
        for (std::size_t i = 0; i < a.size(); ++i) {
            REQUIRE(a[i].pointer == b[i].pointer);
            REQUIRE(a[i].pointer.data() != b[i].pointer.data());
            REQUIRE(a[i].field != b[i].field);
        }
        return std::move(*result);
    }();
    REQUIRE(owned.numerics().source.source.value == 47);
    REQUIRE(owned.numerics().maximum_iterations == 13);
    REQUIRE(owned.catalog().quantities().front().pointer.starts_with("/"));
    REQUIRE(owned.catalog().quantities().front().field.ordinal() > 0);
}
TEST_CASE("Static SI checkpoint value depends on exact terms rather than spelling or source order",
          "[CS-03][IO4-06]") {
    namespace cp = checkpoint_detail;
    const auto root = fs::path(UVLAS_NUMERICS_INPUTS);
    const auto expected = read(root / "si-record.bin");
    const cp::RequirementLimits policy{290, expected.size(), 10000000, {16384, 100000}};
    for (const auto& name : {"high", "reordered", "si_scale", "absolute", "relative"}) {
        CAPTURE(name);
        const auto raw =
            read(root / (std::string_view(name) == "high" ? "high.json" : "reordered.json"));
        const auto request = read(root / (std::string(name) + ".si"));
        const auto input = prepare_static_input(bytes(raw), bytes(request), config);
        REQUIRE(input);
        const auto result = cp::si_requirements(*input, policy);
        REQUIRE(result);
        const bool equivalent =
            std::string_view(name) == "high" || std::string_view(name) == "reordered";
        REQUIRE((*result == expected) == equivalent);
    }
}
#endif
} // namespace
