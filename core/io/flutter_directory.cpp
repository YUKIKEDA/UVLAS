#include "io/flutter_directory.hpp"

#include "io/environment_chunk.hpp"
#include "io/execution_chunk.hpp"
#include "io/flutter_mode_chunk.hpp"
#include "io/flutter_queue_chunk.hpp"

#include <algorithm>
#include <charconv>
#include <map>
#include <set>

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
                           anchor = "flutter_anchor_v1_", point = "flutter_point_v1_",
                           scan = "flutter_scan_v1_";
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
U numbered(std::string_view name, std::string_view prefix) {
    if (!name.starts_with(prefix))
        return 0;
    name.remove_prefix(prefix.size());
    require(!name.empty() && name.front() != '0');
    U id{};
    const auto end = name.data() + name.size();
    const auto r = std::from_chars(name.data(), end, id);
    require(r.ec == std::errc{} && r.ptr == end && id > 0);
    return id;
}
bool accepted(const FlutterAttempt& a) {
    return a.report == FlutterReport::Seed || a.report == FlutterReport::Corrected;
}
void check_words(const CheckpointChunk& c) {
    require(c.dtype == ChunkType::U64 && c.shape.size() == 1 && !c.bytes.empty() &&
            c.bytes.size() % 8 == 0 &&
            c.shape.front() == static_cast<std::int64_t>(c.bytes.size() / 8));
}
struct Archive {
    std::span<CheckpointChunk> points, critical;
};
// Move retained payloads into the manifest range without copying them.
// Even an allocation failure midway through assembly restores every owner.
struct Scratch {
    std::vector<CheckpointChunk>& data;
    std::size_t n;
    Archive archive;
    std::size_t moved{};
    void stage() {
        for (auto blocks : {archive.points, archive.critical})
            for (auto& c : blocks) {
                data.push_back(std::move(c));
                ++moved;
            }
    }
    ~Scratch() {
        std::size_t i = 0;
        for (auto blocks : {archive.points, archive.critical})
            for (auto& c : blocks) {
                if (i == moved)
                    break;
                c = std::move(data[n + i++]);
            }
        while (data.size() > n)
            data.pop_back();
    }
};
numeric::Result<disk::SavedDirectory>
publish(const std::filesystem::path& path, U number, const Fingerprints& ids,
        const FlutterSearch& search, const FlutterQueue& queue,
        std::span<const CaseHistory::Parent> parents, std::vector<CheckpointChunk>& spectra,
        const ExecutionBudget& budget, structure::PgTraceLimits trace, disk::DirectoryLimits plan,
        const std::stop_token& stop, const reference_detail::Handle* pinned,
        std::optional<Archive> all) noexcept {
    return guarded([&] {
        const auto record = take(budget.inspect(stop));
        const auto remaining = record.limit.iterations - record.spent.iterations;
        const auto journal = queue.journal();
        require(!journal.empty() && accepted(journal.back()) &&
                    (all ? all->points.size() == spectra.size()
                         : parents.size() == search.covered_branches.size()),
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
            if (!all)
                last[trial.branch] = &trial;
        }
        require(trials.size() == spectra.size(), stale);
        const auto available = m.chunks - 4 - spectra.size();
        require(last.size() <= available, limit);
        if (all) {
            require(all->points.size() <= available &&
                        all->critical.size() <= available - all->points.size(),
                    limit);
            std::set<U> attempts, seeds;
            for (const auto& item : journal)
                if (item.report == FlutterReport::Seed)
                    seeds.insert(item.trial.attempt);
            require(!seeds.empty() && seeds.size() == all->critical.size(), stale);
            for (auto list : {all->points, all->critical})
                for (const auto& c : list) {
                    require(!stop.stop_requested(), Code::Cancelled);
                    check_words(c);
                    require(c.bytes.size() <= left && c.bytes.size() <= m.chunk_bytes, limit);
                    left -= c.bytes.size();
                    if (list.data() == all->points.data()) {
                        const auto id = numbered(c.name, point);
                        require(trials.contains(id) && attempts.insert(id).second, stale);
                    } else
                        require(seeds.erase(numbered(c.name, scan)) == 1, stale);
                }
            require(seeds.empty(), stale);
        }
        for (const auto& chunk : spectra) {
            require(chunk.bytes.size() <= left, limit);
            left -= chunk.bytes.size();
            const auto index =
                take(inspect_regular_spectrum(chunk, search, trace, m.chunk_bytes, stop));
            auto it = trials.find(index.trial.attempt);
            require(it != trials.end() && *it->second == index.trial, stale);
            trials.erase(it);
        }
        Scratch rollback{spectra, spectra.size(), all.value_or(Archive{})};
        rollback.stage();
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
} // namespace
numeric::Result<disk::SavedDirectory>
commit_flutter(const std::filesystem::path& path, U number, const Fingerprints& ids,
               const FlutterSearch& search, const FlutterQueue& queue,
               std::span<const CaseHistory::Parent> parents, std::vector<CheckpointChunk>& spectra,
               const ExecutionBudget& budget, structure::PgTraceLimits trace,
               disk::DirectoryLimits plan, const std::stop_token& stop,
               const reference_detail::Handle* pinned) noexcept {
    return publish(path, number, ids, search, queue, parents, spectra, budget, trace, plan, stop,
                   pinned, {});
}
numeric::Result<disk::SavedDirectory>
commit_flutter(const std::filesystem::path& path, U number, const Fingerprints& ids,
               const FlutterSearch& search, const FlutterQueue& queue,
               std::vector<CheckpointChunk>& points, std::vector<CheckpointChunk>& spectra,
               std::vector<CheckpointChunk>& critical, const ExecutionBudget& budget,
               structure::PgTraceLimits trace, disk::DirectoryLimits plan,
               const std::stop_token& stop, const reference_detail::Handle* pinned) noexcept {
    return publish(path, number, ids, search, queue, {}, spectra, budget, trace, plan, stop, pinned,
                   Archive{points, critical});
}
numeric::Result<FlutterDirectory>
unpack_flutter(disk::LoadedDirectory&& loaded, const Fingerprints& ids, ManifestLimits cap,
               ExecutionBudget::Clock::time_point validated, numeric::ExecutionLimit current,
               std::optional<U> host, const std::stop_token& stop) noexcept {
    return unpack_flutter(std::move(loaded), ids, cap, FlutterContents::BranchParents, validated,
                          current, host, stop);
}
numeric::Result<FlutterDirectory>
acquire_flutter(const std::filesystem::path& selected, const Fingerprints& ids,
                disk::DirectoryLimits cap, ExecutionBudget::Clock::time_point validated,
                numeric::ExecutionLimit current, std::optional<U> host,
                const std::stop_token& stop) noexcept {
    return acquire_flutter(selected, ids, cap, FlutterContents::BranchParents, validated, current,
                           host, stop);
}
numeric::Result<FlutterDirectory>
unpack_flutter(disk::LoadedDirectory&& loaded, const Fingerprints& ids, ManifestLimits cap,
               FlutterContents contents, ExecutionBudget::Clock::time_point validated,
               numeric::ExecutionLimit current, std::optional<U> host,
               const std::stop_token& stop) noexcept {
    return guarded([&] {
        auto& chunks = loaded.chunks;
        require(!stop.stop_requested(), Code::Cancelled);
        require(chunks.size() <= cap.chunks, limit);
        require(chunks.size() >= 6);
        require(contents == FlutterContents::BranchParents ||
                    contents == FlutterContents::AllPoints,
                Code::InvalidInput);
        const bool full = contents == FlutterContents::AllPoints;
        std::set<U> points, scans, modes;
        ExecutionChunks spent;
        std::size_t count = 0, parents = 0, schedules = 0, environments = 0;
        for (auto& c : chunks) {
            require(!stop.stop_requested(), Code::Cancelled);
            check_words(c);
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
            else if (const auto attempt = numbered(c.name, spectrum)) {
                ++count;
                if (full)
                    require(modes.insert(attempt).second);
            } else if (full && c.name.starts_with(point))
                require(points.insert(numbered(c.name, point)).second);
            else if (full && c.name.starts_with(scan))
                require(scans.insert(numbered(c.name, scan)).second);
            else if (!full && numbered(c.name, anchor))
                ++parents;
            else
                throw corrupt;
        }
        require(!spent.budget.name.empty() && !spent.binding.name.empty() && schedules == 1 &&
                environments == 1 && count);
        if (full)
            require(!scans.empty() && points == modes && std::ranges::includes(points, scans));
        else
            require(parents && parents <= count);
        std::erase_if(chunks, [](const auto& c) { return c.name.empty(); });
        auto budget =
            take(resume_flutter_execution(ids, chunks, cap, spent, validated, current, host, stop));
        FlutterDirectory out{loaded.saved, {}, {}, {}, std::move(budget), {}, {}};
        out.points.reserve(points.size());
        out.critical.reserve(scans.size());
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
            else if (chunk.name.starts_with(point))
                out.points.push_back(std::move(chunk));
            else if (chunk.name.starts_with(scan))
                out.critical.push_back(std::move(chunk));
            else
                out.parents.push_back(std::move(chunk));
        }
        return out;
    });
}
numeric::Result<FlutterDirectory>
acquire_flutter(const std::filesystem::path& selected, const Fingerprints& ids,
                disk::DirectoryLimits cap, FlutterContents contents,
                ExecutionBudget::Clock::time_point validated, numeric::ExecutionLimit current,
                std::optional<U> host, const std::stop_token& stop) noexcept {
    auto loaded = disk::acquire_selected(selected, ids, cap, stop);
    if (!loaded)
        return std::unexpected(loaded.error());
    return unpack_flutter(std::move(*loaded), ids, cap.manifest, contents, validated, current, host,
                          stop);
}
} // namespace uvlas::io
