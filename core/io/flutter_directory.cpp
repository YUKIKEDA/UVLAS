#include "io/flutter_directory.hpp"

#include "io/environment_chunk.hpp"
#include "io/execution_chunk.hpp"
#include "io/flutter_mode_chunk.hpp"
#include "io/flutter_queue_chunk.hpp"

#include <algorithm>
#include <charconv>
#include <map>

namespace uvlas::io {
namespace {
namespace disk = checkpoint_detail;
using numeric::Code;
using numeric::ExecutionBudget;
using numeric::Failure;
using U = std::uint64_t;
constexpr auto corrupt = Code::CheckpointCorrupt;
constexpr auto limit = Code::ResourceExceeded;
constexpr auto stale = Code::StaleGeneration;
constexpr std::string_view queue_name = "flutter_queue_v1", spectrum = "flutter_regular_v1_",
                           anchor = "flutter_anchor_v1_";
void require(bool ok, Code reason = corrupt) {
    if (!ok)
        throw reason;
}
template <class T>
T take(numeric::Result<T> r) {
    if (!r)
        throw r.error();
    return std::move(*r);
}
template <class F>
auto guarded(F&& f) noexcept -> numeric::Result<decltype(f())> {
    try {
        return f();
    } catch (const Failure& failure) {
        return std::unexpected(failure);
    } catch (Code code) {
        return std::unexpected(Failure(code, "flutter.directory"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(limit, "flutter.directory"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(limit, "flutter.directory"));
    } catch (...) {
        return std::unexpected(Failure(corrupt, "flutter.directory"));
    }
}
bool numbered(std::string_view name, std::string_view prefix) {
    if (!name.starts_with(prefix))
        return false;
    name.remove_prefix(prefix.size());
    require(!name.empty() && name.front() != '0');
    U id{};
    const auto end = name.data() + name.size();
    const auto r = std::from_chars(name.data(), end, id);
    require(r.ec == std::errc{} && r.ptr == end && id > 0);
    return true;
}
bool accepted(const FlutterAttempt& a) {
    return a.report == FlutterReport::Seed || a.report == FlutterReport::Corrected;
}
struct Scratch {
    std::vector<CheckpointChunk>& data;
    std::size_t n;
    ~Scratch() {
        while (data.size() > n)
            data.pop_back();
    }
};
} // namespace
numeric::Result<disk::SavedDirectory>
commit_flutter(const std::filesystem::path& path, U number, const Fingerprints& ids,
               const FlutterSearch& search, const FlutterQueue& queue,
               std::span<const CaseHistory::Parent> parents, std::vector<CheckpointChunk>& spectra,
               const ExecutionBudget& budget, structure::PgTraceLimits trace,
               disk::DirectoryLimits plan, const std::stop_token& stop,
               const reference_detail::Handle* pinned) noexcept {
    return guarded([&] {
        const auto record = take(budget.inspect(stop));
        const auto remaining = record.limit.iterations - record.spent.iterations;
        const auto journal = queue.journal();
        require(!journal.empty() && accepted(journal.back()) &&
                    parents.size() == search.covered_branches.size(),
                stale);
        const auto& m = plan.manifest;
        require(m.chunks >= 4 && spectra.size() <= m.chunks - 4 && m.total_bytes >= 64 &&
                    m.chunk_bytes >= 32 && journal.size() <= trace.rows &&
                    parents.size() <= trace.rows,
                limit);
        U left = m.total_bytes - 64;
        std::map<U, const FlutterTrial*> trials, last;
        for (const auto& item : journal) {
            require(!stop.stop_requested(), Code::Cancelled);
            if (!accepted(item))
                continue;
            const auto& trial = item.trial;
            require(trials.emplace(trial.attempt, &trial).second, stale);
            last[trial.branch] = &trial;
        }
        require(trials.size() == spectra.size(), stale);
        require(last.size() <= m.chunks - 4 - spectra.size(), limit);
        for (const auto& chunk : spectra) {
            require(chunk.bytes.size() <= left, limit);
            left -= chunk.bytes.size();
            const auto index =
                take(inspect_regular_spectrum(chunk, search, trace, m.chunk_bytes, stop));
            auto it = trials.find(index.trial.attempt);
            require(it != trials.end() && *it->second == index.trial, stale);
            trials.erase(it);
        }
        Scratch rollback{spectra, spectra.size()};
        auto cap = [&] { return std::min(left, m.chunk_bytes); };
        auto append = [&](CheckpointChunk chunk) {
            require(chunk.bytes.size() <= left, limit);
            left -= chunk.bytes.size();
            spectra.push_back(std::move(chunk));
        };
        append(take(flutter_queue_chunk(queue, trace, cap(), stop)));
        for (std::size_t i = 0; i < parents.size(); ++i) {
            require(!stop.stop_requested(), Code::Cancelled);
            const auto id = search.covered_branches[i];
            const auto it = last.find(id);
            const auto& p = parents[i];
            if (it == last.end()) {
                require(!p, stale);
                continue;
            }
            require(p &&
                        p->matches(search.source.digest, search.requirements.digest, id,
                                   budget.window().origin, remaining) &&
                        p->speed() == it->second->speed &&
                        p->equilibrium().branch.conditions.key.generation == it->second->attempt,
                    stale);
            append(take(CaseHistory::save_anchor(*p, trace, cap(), stop)));
            last.erase(it);
        }
        require(last.empty(), stale);
        append(take(environment_chunk(cap(), stop)));
        auto clock = take(flutter_execution_chunks(ids, spectra, m, budget, stop));
        spectra.push_back(std::move(clock.budget));
        spectra.push_back(std::move(clock.binding));
        (void)take(budget.inspect(stop));
        return take(disk::commit(path, number, ids, spectra, plan, stop, pinned));
    });
}
numeric::Result<FlutterDirectory>
unpack_flutter(disk::LoadedDirectory&& loaded, const Fingerprints& ids, ManifestLimits cap,
               ExecutionBudget::Clock::time_point validated, numeric::ExecutionLimit current,
               std::optional<U> host, const std::stop_token& stop) noexcept {
    return guarded([&] {
        auto& chunks = loaded.chunks;
        require(!stop.stop_requested(), Code::Cancelled);
        require(chunks.size() <= cap.chunks, limit);
        require(chunks.size() >= 6);
        ExecutionChunks spent;
        std::size_t count = 0, parents = 0, schedules = 0, environments = 0;
        for (auto& c : chunks) {
            require(!stop.stop_requested(), Code::Cancelled);
            require(c.dtype == ChunkType::U64 && c.shape.size() == 1 && !c.bytes.empty() &&
                    c.bytes.size() % 8 == 0 &&
                    c.shape.front() == static_cast<std::int64_t>(c.bytes.size() / 8));
            if (c.name == "resume-budget-v1" || c.name == "execution_binding_v1") {
                auto& part = c.name == "resume-budget-v1" ? spent.budget : spent.binding;
                require(part.name.empty());
                part = std::move(c);
                c.name.clear();
            } else if (c.name == "execution_environment_v1") {
                ++environments;
                if (auto checked = check_environment(c, stop); !checked)
                    throw checked.error();
            } else if (c.name == queue_name)
                ++schedules;
            else if (numbered(c.name, spectrum))
                ++count;
            else if (numbered(c.name, anchor))
                ++parents;
            else
                throw corrupt;
        }
        require(!spent.budget.name.empty() && !spent.binding.name.empty() && schedules == 1 &&
                environments == 1 && parents && parents <= count);
        std::erase_if(chunks, [](const auto& c) { return c.name.empty(); });
        auto budget =
            take(resume_flutter_execution(ids, chunks, cap, spent, validated, current, host, stop));
        FlutterDirectory out{loaded.saved, {}, {}, {}, std::move(budget)};
        out.spectra.reserve(count);
        out.parents.reserve(parents);
        for (auto& chunk : chunks) {
            require(!stop.stop_requested(), Code::Cancelled);
            if (chunk.name == "execution_environment_v1")
                continue;
            if (chunk.name == queue_name)
                out.schedule = std::move(chunk);
            else if (chunk.name.starts_with(spectrum))
                out.spectra.push_back(std::move(chunk));
            else
                out.parents.push_back(std::move(chunk));
        }
        return out;
    });
}
numeric::Result<FlutterDirectory>
acquire_flutter(const std::filesystem::path& selected, const Fingerprints& ids,
                disk::DirectoryLimits cap, ExecutionBudget::Clock::time_point validated,
                numeric::ExecutionLimit current, std::optional<U> host,
                const std::stop_token& stop) noexcept {
    auto loaded = disk::acquire_selected(selected, ids, cap, stop);
    if (!loaded)
        return std::unexpected(loaded.error());
    return unpack_flutter(std::move(*loaded), ids, cap.manifest, validated, current, host, stop);
}
} // namespace uvlas::io
