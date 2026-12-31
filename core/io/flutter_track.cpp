#include "io/flutter_track.hpp"

#include "io/external_detail.hpp"
#include "io/flutter_accuracy_detail.hpp"
#include "io/flutter_mode_chunk.hpp"
#include "structure/pg_chart_detail.hpp"

#include <algorithm>
#include <type_traits>
#include <utility>

namespace uvlas::io {
using numeric::Code;
using numeric::Failure;
numeric::Result<void> FlutterTrack::append(const FlutterSearch& search, const FlutterTrial& trial,
                                           const CaseHistory& point, numeric::EigenStamp stamp,
                                           std::size_t count, const Check& check,
                                           const std::stop_token& stop,
                                           std::optional<CaseHistory::Regularity> proof) noexcept {
    const FlutterMode::Frame frame{point.input(), point.execution_budget(), point.endpoint_key(),
                                   point.order()};
    return extend(search, trial, frame, stamp, point, count, check, stop, std::move(proof));
}
numeric::Result<void> FlutterTrack::restore(const FlutterSearch& search, const StaticInput& input,
                                            const ModeBinding& binding,
                                            const numeric::ExecutionBudget& budget,
                                            std::vector<CheckedMode>&& roots,
                                            const std::stop_token& stop,
                                            std::optional<CaseHistory::Regularity> proof) noexcept {
    const FlutterMode::Frame frame{input, budget, binding.key, binding.diagonal.size()};
    return extend(search, binding.trial, frame, binding.stamp, binding, roots.size(), roots, stop,
                  std::move(proof));
}
template <class Source, class Roots>
numeric::Result<void> FlutterTrack::extend(const FlutterSearch& search, const FlutterTrial& trial,
                                           const FlutterMode::Frame& point,
                                           numeric::EigenStamp stamp, const Source& source,
                                           std::size_t count, Roots& roots,
                                           const std::stop_token& stop,
                                           std::optional<CaseHistory::Regularity> proof) noexcept
    try {
    constexpr bool live = std::is_same_v<Source, CaseHistory>;
    if (const auto clock = point.budget.inspect(stop); !clock)
        return std::unexpected(clock.error());
    if (!count)
        throw Code::InvalidInput;
    if constexpr (live) {
        if (!roots || !source.anchor())
            throw Code::InvalidInput;
        if (source.model().plate.step != trial.step ||
            bool(source.anchor()->tangent()) != trial.from.has_value())
            throw Code::StaleGeneration;
    }
    if (proof && proof->rank.kind != numeric::BranchKind::Regular)
        throw Code::RankUnresolved;
    const auto& data = point.input.plate().input().data();
    const auto key = point.key;
    if (trial.source != search.source.digest || trial.requirements != search.requirements.digest ||
        data.source.digest != trial.source || data.requirements.digest != trial.requirements ||
        trial.step != search.step || !data.window || data.window->step != trial.step ||
        trial.branch != data.branch || trial.speed != data.speed ||
        std::ranges::find(search.covered_branches, trial.branch) == search.covered_branches.end() ||
        !trial.attempt || trial.attempt != key.generation || stamp.generation != key.generation ||
        stamp.model != key.model || stamp.trial != key.trial ||
        (!points_.empty() && (trial.attempt <= points_.back().trial.attempt ||
                              trial.source != points_.back().trial.source ||
                              trial.requirements != points_.back().trial.requirements)))
        throw Code::StaleGeneration;
    if (points_.size() >= search.maximum_points || points_.size() >= cap_.rows ||
        count > matching_.roots)
        throw Code::ResourceExceeded;
    if (std::ranges::none_of(search.intervals, [&](const auto& range) {
            return range.lower <= trial.speed && trial.speed <= range.upper;
        }))
        throw Code::StaleGeneration;
    const TrackedSpectrum* parent = nullptr;
    if (trial.from) {
        for (auto it = points_.rbegin(); it != points_.rend(); ++it) {
            if (stop.stop_requested())
                throw Code::Cancelled;
            if (it->trial.branch == trial.branch) {
                parent = &*it;
                break;
            }
        }
        if (!parent || parent->trial.attempt != trial.parent ||
            parent->trial.speed != *trial.from || *trial.from >= trial.speed)
            throw Code::StaleGeneration;
        if (parent->regularity.has_value() != proof.has_value())
            throw Code::StaleGeneration;
        if (parent->roots.size() != count)
            throw Code::EigenCoverageUnresolved;
    } else if (trial.parent)
        throw Code::StaleGeneration;
    // Retained payload is distinct from each short-lived chart and eigensolver
    // workspace. Admit every vector before invoking the expensive checker.
    using namespace structure::chart_detail;
    using namespace schema_detail;
    const auto root = ExternalAccess::root(point.input.catalog());
    const auto bytes = integer(field(field(root, "resources"), "maximum_memory_bytes"));
    if (bytes <= 0 || retained_ > static_cast<std::uint64_t>(bytes))
        throw Code::ResourceExceeded;
    auto cap = cap_;
    cap.bytes = std::min(cap.bytes, static_cast<std::uint64_t>(bytes));
    Work work{cap, stop};
    work.bytes = retained_;
    work.check(trial.speed);
    work.check(trial.step);
    if (trial.from)
        work.check(*trial.from);
    // Step, speed, optional parent speed and optional contraction bound.
    storage<TrackedSpectrum>(work, 1, 4);
    if (proof && proof->rank.contraction)
        work.check(*proof->rank.contraction);
    storage<numeric::AngleDecision>(work, count);
    storage<CheckedMode>(work, count, 4);
    storage<FlutterMode>(work, count, 2);
    storage<numeric::RootGroup>(work, count);
    storage<std::array<std::size_t, 2>>(work, count);
    const auto columns = point.input.plate().trial().chart.equations().data().columns;
    for (std::size_t i = 0; i < count; ++i) {
        storage<numeric::Multiplier>(work, point.order);
        storage<double>(work, point.order);
        for (unsigned j = 0; j < 4; ++j)
            storage<structure::PgTriple>(work, columns, 3);
    }
    if constexpr (!live) {
        if (proof)
            flutter_detail::verify_regularity(point.input, *proof);
        const auto conditions =
            point.input.plate().input().conditions(key, trial.step, data.window->intervals);
        if (!conditions)
            return std::unexpected(conditions.error());
        for (std::size_t i = 0; i < source.origin.size(); ++i)
            if (source.origin[i].hi != conditions->origin[i].hi ||
                source.origin[i].lo != conditions->origin[i].lo)
                throw Code::StaleGeneration;
        const auto expected = history_diagonal(point.input, point.budget,
                                               {cap.integer_bits, cap.actions - work.actions},
                                               cap.bytes - work.bytes, stop);
        if (!expected)
            return std::unexpected(expected.error());
        if (!std::ranges::equal(*expected, source.diagonal))
            throw Code::StaleGeneration;
        flutter_detail::verify_modes(source, roots, work);
    }
    TrackedSpectrum next{trial, {}, {}, {}, {}, std::move(proof)};
    next.roots.reserve(count);
    next.modes.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        work.charge();
        auto value = [&]() -> numeric::Result<CheckedMode> {
            if constexpr (live)
                return roots(i);
            else
                return std::move(roots[i]);
        }();
        if (!value)
            return std::unexpected(value.error());
        if (value->pair.requested.residual.scope != trial.branch ||
            value->endpoint_loads.real.key != key || value->endpoint_loads.imag.key != key ||
            value->pair.requested.normalization.scope != trial.branch ||
            (value->pair.requested.backward &&
             value->pair.requested.backward->scope != trial.branch))
            throw Code::StaleGeneration;
        if (value->pair.diagonal.size() != point.order)
            throw Code::InvalidInput;
        if (const auto& rates = value->rates.principal) {
            work.check(rates->growth.lower);
            work.check(rates->growth.upper);
            work.check(rates->angular_frequency.lower);
            work.check(rates->angular_frequency.upper);
        }
        auto mode = FlutterMode::prepare(point, value->pair, stamp, cap, stop);
        if (!mode)
            return std::unexpected(mode.error());
        next.modes.push_back(std::move(*mode));
        next.roots.push_back(std::move(*value));
    }
    if (parent) {
        auto groups = FlutterMode::match(parent->modes, next.modes, search, matching_,
                                         cap.integer_bits, stop);
        if (!groups)
            return std::unexpected(groups.error());
        next.from_parent = std::move(*groups);
        next.angles.reserve(next.from_parent.size());
        for (const auto& group : next.from_parent) {
            work.charge();
            const numeric::SubspaceLimits limits{matching_, cap.integer_bits,
                                                 cap.bytes - work.bytes};
            auto angle =
                FlutterMode::subspace(parent->modes, next.modes, group, search, limits, stop);
            if (!angle)
                return std::unexpected(angle.error());
            next.angles.push_back(*angle);
        }
    }
    if (const auto clock = point.budget.inspect(stop); !clock)
        return std::unexpected(clock.error());
    points_.push_back(std::move(next));
    retained_ = work.bytes;
    cap_.bytes = cap.bytes;
    return {};
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.track"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.track"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.track"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "flutter.track"));
}
numeric::Result<CriticalScan> FlutterTrack::scan(std::uint64_t seed, FlutterQueueLimits limits,
                                                 const Qualify& qualify, const Confirm& confirm,
                                                 const std::stop_token& stop) const noexcept {
    return scan_chain<CriticalScan>(seed, limits, qualify, confirm, stop);
}
numeric::Result<GroupCriticalScan>
FlutterTrack::scan_groups(std::uint64_t seed, FlutterQueueLimits limits, const Qualify& qualify,
                          const ConfirmGroup& confirm, const std::stop_token& stop) const noexcept {
    return scan_chain<GroupCriticalScan>(seed, limits, qualify, confirm, stop);
}
template <class Scan, class Link>
numeric::Result<Scan> FlutterTrack::scan_chain(std::uint64_t seed, FlutterQueueLimits limits,
                                               const Qualify& qualify, const Link& confirm,
                                               const std::stop_token& stop) const noexcept try {
    using namespace structure::chart_detail;
    Work work{cap_, stop};
    work.bytes = retained_;
    std::vector<GrowthPoint> chain;
    const TrackedSpectrum* parent = nullptr;
    auto rows = limits.rows;
    if (stop.stop_requested())
        throw Code::Cancelled;
    for (const auto& point : points_) {
        work.charge();
        const auto& trial = point.trial;
        if (!parent) {
            if (trial.attempt != seed)
                continue;
            if (trial.parent)
                throw Code::InvalidInput;
        } else {
            if (trial.branch != parent->trial.branch)
                continue;
            if (!trial.parent)
                break;
            if (trial.parent != parent->trial.attempt)
                throw Code::StaleGeneration;
        }
        if (chain.size() >= limits.trials || point.roots.size() > rows)
            throw Code::ResourceExceeded;
        rows -= point.roots.size();
        storage<GrowthPoint>(work, 1, 4);
        storage<GrowthObservation>(work, point.roots.size(), 5);
        storage<GrowthLink>(work, point.from_parent.size());
        storage<std::size_t>(work, point.roots.size());
        storage<std::size_t>(work, point.roots.size());
        GrowthPoint next{trial, {}, {}};
        next.roots.reserve(point.roots.size());
        next.from_parent.reserve(point.from_parent.size());
        for (std::size_t j = 0; j < point.roots.size(); ++j) {
            work.charge();
            ModeQualification q{};
            if (qualify) {
                auto result = qualify(point, j);
                if (!result)
                    return std::unexpected(result.error());
                q = std::move(*result);
                if (q.uncertainty)
                    work.check(*q.uncertainty);
            }
            next.roots.push_back({point.roots[j].rates, std::move(q.uncertainty), q.eligible});
        }
        for (std::size_t j = 0; j < point.from_parent.size(); ++j) {
            work.charge();
            const auto& group = point.from_parent[j];
            const auto angle = point.angles.at(j);
            bool confirmed = false;
            if (parent && confirm && angle == numeric::AngleDecision::Within &&
                group.reference.size() == group.observed.size()) {
                if constexpr (std::is_same_v<Scan, GroupCriticalScan>) {
                    if (group.reference.size() > 1) {
                        auto result = confirm(*parent, point, group);
                        if (!result)
                            return std::unexpected(result.error());
                        confirmed = *result;
                    }
                } else if (group.reference.size() == 1) {
                    auto result =
                        confirm(*parent, group.reference.front(), point, group.observed.front());
                    if (!result)
                        return std::unexpected(result.error());
                    confirmed = *result;
                }
            }
            next.from_parent.push_back({group, angle, confirmed});
        }
        chain.push_back(std::move(next));
        parent = &point;
    }
    if (!parent)
        throw Code::StaleGeneration;
    if constexpr (std::is_same_v<Scan, GroupCriticalScan>)
        return group_critical_intervals(chain, limits, stop);
    else
        return critical_intervals(chain, limits, stop);
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.scan"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.scan"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.scan"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "flutter.scan"));
}
} // namespace uvlas::io
