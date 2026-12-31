#include "app/flutter_archive.hpp"

#include "io/checkpoint_native.hpp"
#include "io/flutter_directory.hpp"
#include "io/flutter_scan_chunk.hpp"

#include <algorithm>

namespace uvlas::app {
namespace {
using numeric::Code;
using numeric::Failure;
template <class T>
T take(numeric::Result<T>&& result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
template <class F>
numeric::Result<void> run(const F& f) noexcept try {
    f();
    return {};
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.checkpoint"));
} catch (const io::reference_detail::Stop& error) {
    return std::unexpected(Failure(error.code, "flutter.checkpoint"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.checkpoint"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "flutter.checkpoint"));
}
} // namespace
numeric::Result<void> FlutterArchive::capture(const io::CaseHistory& h,
                                              const io::ModeBinding& binding,
                                              const io::TrackedSpectrum& current,
                                              const std::stop_token& stop) noexcept {
    return run([&] {
        if (!stride || !current.regularity || current.trial != binding.trial || !h.anchor() ||
            h.endpoint_key() != binding.key || points.size() != spectra.size())
            throw Code::StaleGeneration;
        const auto n = take(io::regular_spectrum_order(h.input()));
        const auto cap = limits.manifest.chunk_bytes;
        auto spectrum = take(io::regular_spectrum_chunk(binding, current.roots, *current.regularity,
                                                        n, trace, std::min(cap, remaining), stop));
        const auto left = remaining - spectrum.bytes.size();
        auto point = take(io::CaseHistory::save_anchor(*h.anchor(), trace, std::min(cap, left),
                                                       stop, io::CaseHistory::AnchorSlot::Trial));
        const auto after = left - point.bytes.size();
        points.push_back(std::move(point));
        try {
            spectra.push_back(std::move(spectrum));
        } catch (...) {
            points.pop_back();
            throw;
        }
        remaining = after;
    });
}
numeric::Result<void> FlutterArchive::publish(const io::FlutterQueue& schedule,
                                              const io::FlutterTrack& track,
                                              const io::FlutterProgress& progress,
                                              const std::stop_token& stop) noexcept {
    return run([&] {
        if (!stride || points.empty() || track.points().size() != points.size() ||
            points.size() != spectra.size() || schedule.journal().empty() ||
            schedule.journal().back().trial != track.points().back().trial)
            throw Code::StaleGeneration;
        if (points.size() % stride)
            return;
        // The public API never evicts an existing generation.
        if (points.size() / stride > retain)
            throw Failure(Code::ResourceExceeded, "flutter.retain");
        auto budget = take(progress.checkpoint_budget(stop));
        auto critical = take(io::flutter_scan_chunks(
            track, queue, trace, std::min(remaining, limits.manifest.chunk_bytes), stop));
        if (!handle.valid()) {
            const auto& root = io::reference_detail::RestartAccess::root(source.input());
            try {
                handle = io::checkpoint_native::directory(root, directory, true);
            } catch (Code code) {
                if (!resumed || code != Code::InvalidInput)
                    throw;
                handle = io::checkpoint_native::directory(root, directory, false);
            }
        }
        (void)take(io::commit_flutter({}, track.points().back().trial.attempt, ids, search,
                                      schedule, points, spectra, critical, budget, trace, limits,
                                      stop, &handle));
    });
}
} // namespace uvlas::app
