#include "coupled/advance_j1.hpp"
#include "coupled/endpoint_history.hpp"
#include "coupled/test_recovery_trial.hpp"
#include "io/checkpoint_manifest.hpp"
#include "io/endpoint_chunks.hpp"
#include "io/execution_chunk.hpp"
#include "structure/pg_history_detail.hpp"

#include <boost/hash2/sha2.hpp>

#include <fstream>
namespace {
using Budget = uvlas::numeric::ExecutionBudget;
using Bytes = std::span<const unsigned char>;
using Archive = std::vector<unsigned char>;
constexpr j1::EndpointHistoryLimits storage{
    {{{10'000'000, cap, cap}, 1'000'000}, 16'000'000}, 64'000'000, cap};
j1::EndpointPolicy policy() {
    auto r = budget;
    r.kinematic = 0;
    r.force = Q(1e-8);
    r.acceleration_gap = 0;
    return {{r.transient, {4096, 0}, {1, 1, 1, 1, 1, 1}, cap}, r};
}
Archive start(Trial& t, const j1::EndpointPolicy& p) {
    const j1::InitialForcing forcing{{{t.id, t.r}, {t.id, t.u}, {t.id, t.zero}}, xyz(0, -2, 0), {}};
    const auto solved = take(j1::initialize_empty(t.model, forcing, p.initial));
    t.parent = solved.parent;
    return take(j1::save_initial_history(t.model, forcing, solved, p.initial, storage.start));
}
j1::TransientAction balanced(Trial& t, Budget* execution = nullptr) {
    const auto free = t.run();
    for (std::size_t i = 0; i < t.f.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            t.f[i][k] = -free.aerodynamic.value.force[i][k];
    // Only the manufactured external load comes from the reference trial.
    // The solver must reconstruct both types of wake positions from the parent.
    const auto p = policy();
    const j1::AdvanceLimits controls{{p.recovery.transient, {1ULL << 24, 32, 128}, 1e-8, .1, 6, 8},
                                     p.recovery.max_unknowns,
                                     p.recovery.work,
                                     p.recovery.acceleration_gap};
    auto accepted = take(j1::advance_transient(t.model, {t.parent, {t.id, t.f}, t.wind, {}},
                                               controls, {}, execution));
    REQUIRE(accepted.step.fractions.empty());
    REQUIRE(accepted.recovered.candidate->grid().key == t.key);
    return std::move(accepted.step.endpoint);
}
j1::EndpointForcing forcing(const Trial& t) {
    return {{t.id, t.f}, t.wind, {}};
}
void second_trial(Trial& t) {
    ++t.key.trial;
    t.wind = xyz(0, -2, .25);
    t.x.clear();
    t.dx.clear();
    auto add = [&](uvlas::aero::Material id, Position x) {
        x[1].hi -= 1;
        x[2].hi += .09375;
        t.x.push_back({id, x});
        t.dx.push_back({id, {}});
    };
    for (const auto& row : t.parent->wake()->rows())
        add(row.id, row.position);
    for (const auto& node : t.parent->wake()->front())
        add({node.id.point, {1}}, node.position);
}
TEST_CASE("Restored endpoints retain the physical load and true BDF2 rate across a second save",
          "[J1-D01][J1-D08][IO4-06]") {
    Trial t;
    const auto p = policy();
    const auto initial = start(t, p);
    j1::ParentHistory saved;
    double previous = 0;
    for (unsigned n = 1; n <= 2; ++n) {
        if (n == 2)
            second_trial(t);
        const auto a = balanced(t);
        const auto original = take(j1::recover_endpoint(t.model, t.input(), a, p.recovery));
        const j1::Predecessor prior =
            n == 1 ? j1::Predecessor{Bytes(initial)} : j1::Predecessor{std::cref(saved)};
        auto data = take(j1::save_endpoint(t.model, prior, forcing(t), a, p, storage));
        auto restored =
            take(j1::restore_endpoint(t.model, t.key, {n}, forcing(t), data, p, storage));
        REQUIRE(restored.recovered.candidate != original.candidate);
        REQUIRE(restored.recovered.candidate == restored.action.candidate);
        REQUIRE(restored.recovered.a_bal == original.a_bal);
        REQUIRE(restored.recovered.support == original.support);
        REQUIRE(restored.recovered.lambda_bal == original.lambda_bal);
        REQUIRE(restored.recovered.dh_v == original.dh_v);
        REQUIRE(restored.recovered.difference == original.difference);
        REQUIRE(restored.action.aerodynamic.value.force == a.aerodynamic.value.force);
        REQUIRE(restored.action.aerodynamic.value.force != t.zero);
        const auto& row = restored.recovered.rows.front();
        const auto gamma = row.equation.circulation;
        REQUIRE(std::abs(center(row.rate) - (3 * gamma - 4 * previous)) < 1e-14);
        REQUIRE(std::abs(center(row.rate) - 2 * (gamma - previous)) > 1e-5);
        previous = gamma;
        t.parent = restored.recovered.candidate;
        saved = std::move(restored.current);
    }
}
TEST_CASE("Checkpoint replay checks forcing policy and physical outputs after digest verification",
          "[J1-D08][IO4-06][N4-08]") {
    Trial t;
    auto p = policy();
    const auto initial = start(t, p);
    const auto a = balanced(t);
    auto bytes = take(j1::save_endpoint(t.model, Bytes(initial), forcing(t), a, p, storage));
    auto check = [&](Code expected) {
        const auto result =
            j1::restore_endpoint(t.model, t.key, {1}, forcing(t), bytes, p, storage);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == expected);
    };
    auto low = storage;
    low.bytes = bytes.size() - 1;
    auto limited = j1::restore_endpoint(t.model, t.key, {1}, forcing(t), bytes, p, low);
    REQUIRE_FALSE(limited);
    REQUIRE(limited.error().code == Code::ResourceExceeded);
    std::stop_source source;
    source.request_stop();
    auto stopped = j1::restore_endpoint(t.model, t.key, {1}, forcing(t), bytes, p, storage,
                                        source.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    ++t.key.trial;
    check(Code::StaleGeneration);
    --t.key.trial;
    t.wind[2].lo = 1e-30;
    check(Code::CheckpointIncompatible);
    t.wind[2].lo = 0;
    t.f[0][1] += 1;
    check(Code::CheckpointIncompatible);
    t.f[0][1] -= 1;
    p.recovery.transient.flow.output_width *= 2;
    check(Code::CheckpointIncompatible);
    p = policy();
    bytes.back() ^= 1;
    check(Code::CheckpointCorrupt);
    const auto payload = bytes.size() - 32;
    bytes[payload - 8] ^= 1;
    boost::hash2::sha2_256 hash;
    hash.update(bytes.data(), payload);
    std::ranges::copy(hash.result(), bytes.begin() + static_cast<std::ptrdiff_t>(payload));
    check(Code::CheckpointCorrupt);
}
// These two hidden cases run in separate processes and a private directory.
// The load file is an independent stand-in for the caller's forcing history.
void write_image(const char* path, const Archive& bytes) {
    std::ofstream file(path, std::ios::binary | std::ios::noreplace);
    REQUIRE(file.good());
    file.write(reinterpret_cast<const char*>(bytes.data()),
               static_cast<std::streamsize>(bytes.size()));
    file.close();
    REQUIRE(file.good());
}
Archive read_image(const char* path) {
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    REQUIRE(file.good());
    const std::streamoff n = file.tellg();
    REQUIRE(n >= 0);
    REQUIRE(n <= static_cast<std::streamoff>(storage.bytes));
    Archive result(static_cast<std::size_t>(n));
    file.seekg(0);
    file.read(reinterpret_cast<char*>(result.data()), static_cast<std::streamsize>(n));
    REQUIRE(file.good());
    return result;
}
Archive next_image(Trial& t, const j1::ParentHistory& previous, Budget& running) {
    second_trial(t);
    const auto a = balanced(t, &running);
    return take(j1::save_endpoint(t.model, std::cref(previous), forcing(t), a, policy(), storage));
}
namespace io = uvlas::io;
constexpr io::ManifestLimits manifest_limits{
    {200000, 64, 12000, 12000, 4096, 128, 200000, io::Admission::EstimateAdmission, 1ULL << 32},
    32ULL << 20,
    256,
    4,
    10000000,
    32000000};
constexpr io::EndpointChunkLimits chunk_limits{256, 10000000, 32000000, cap};
// Stand-ins for the seven independently prepared input groups in this
// format test. Do not infer any of them from the saved manifest.
constexpr io::Fingerprints identities() {
    io::Fingerprints ids{};
    for (std::size_t i = 0; i < ids.size(); ++i)
        ids[i].fill(static_cast<unsigned char>(i + 1));
    return ids;
}
void write_outputs(const Trial& t, const j1::TransientAction& a, const j1::EndpointPolicy& p,
                   Bytes image, const Budget& run) {
    const auto result = take(j1::recover_endpoint(t.model, t.input(), a, p.recovery));
    auto chunks = take(io::endpoint_chunks(t.model, a, result, chunk_limits));
    chunks.push_back(take(io::execution_chunk(image, run)));
    const auto manifest = take(io::encode_manifest(identities(), chunks, manifest_limits));
    for (const auto& c : chunks)
        write_image(("chunk-" + c.name + ".bin").c_str(), c.bytes);
    write_image("manifest.json", Archive(manifest.begin(), manifest.end()));
}
std::vector<io::CheckpointChunk> read_outputs() {
    const auto manifest = read_image("manifest.json");
    const auto specs = take(
        io::decode_manifest(identities(), std::as_bytes(std::span(manifest)), manifest_limits));
    std::vector<io::CheckpointChunk> chunks;
    for (const auto& c : specs) {
        auto payload = read_image(("chunk-" + c.name + ".bin").c_str());
        chunks.push_back({c.name, c.dtype, c.shape, std::move(payload), c.sha256});
    }
    REQUIRE(io::verify_chunks(specs, chunks, manifest_limits));
    return chunks;
}
TEST_CASE("Write continuous J1 images", "[.process][IO4-06][J1-D08]") {
    constexpr uvlas::numeric::ExecutionRecord prior{{3600000000000ULL, 20}, {6000000000ULL, 19}};
    auto run = take(Budget::start(Budget::Clock::now(), prior.limit, prior));
    Trial t;
    const auto p = policy();
    const auto initial = start(t, p);
    const auto a = balanced(t, &run);
    const auto image = take(j1::save_endpoint(t.model, Bytes(initial), forcing(t), a, p, storage));
    write_image("first.bin", image);
    write_outputs(t, a, p, image, run);
    const std::stop_token stop;
    trace_detail::Work work{cap, stop};
    Archive load;
    shell::history_detail::Writer w{work, storage.bytes, &load};
    w.values(t.f);
    write_image("forcing.bin", load);
    const auto previous =
        take(j1::save_transient_parent(t.model, a, p.recovery.transient, storage.start.blocks));
    t.parent = a.candidate;
    write_image("continuous.bin", next_image(t, previous, run));
}
TEST_CASE("Resume J1 from the first image", "[.process][IO4-06][J1-D08]") {
    Trial t;
    const auto validated = Budget::Clock::now();
    t.parent.reset();
    const std::stop_token stop;
    trace_detail::Work work{cap, stop};
    const auto load = read_image("forcing.bin");
    shell::history_detail::Reader reader{work, load};
    t.f = reader.values(t.f.size());
    REQUIRE(reader.bytes.empty());
    const auto image = read_image("first.bin");
    const auto chunks = read_outputs();
    REQUIRE(chunks.size() == 106);
    const auto& saved = chunks.front();
    constexpr uvlas::numeric::ExecutionLimit current{7200000000000ULL, 30};
    auto run = take(io::resume_execution(saved, image, validated, current));
    REQUIRE_FALSE(io::resume_execution(saved, load, validated, current));
    REQUIRE_FALSE(io::resume_execution(saved, image, validated, {1, 30}));
    auto invalid = saved;
    invalid.bytes[24] ^= 1;
    REQUIRE_FALSE(io::resume_execution(invalid, image, validated, current));
    invalid = saved;
    invalid.shape = {3, 3};
    REQUIRE_FALSE(io::resume_execution(invalid, image, validated, current));
    std::stop_source cancelled;
    cancelled.request_stop();
    REQUIRE_FALSE(
        io::resume_execution(saved, image, validated, current, {}, cancelled.get_token()));
    const auto first =
        take(j1::restore_endpoint(t.model, t.key, {1}, forcing(t), image, policy(), storage));
    REQUIRE(io::check_endpoint_chunks(t.model, first.action, first.recovered,
                                      std::span(chunks).subspan(1), chunk_limits));
    const auto record = take(run.inspect({}));
    REQUIRE(record.limit.iterations == 20);
    REQUIRE(record.limit.nanoseconds == 3600000000000ULL);
    REQUIRE(record.spent.iterations == 19);
    REQUIRE(record.spent.nanoseconds >= 6000000000ULL);
    t.parent = first.recovered.candidate;
    write_image("resumed.bin", next_image(t, first.current, run));
    REQUIRE(run.begin_iteration({}));
    REQUIRE_FALSE(run.begin_iteration({}));
}
} // namespace
