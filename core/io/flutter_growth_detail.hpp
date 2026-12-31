#pragma once
#include "io/flutter_track.hpp"
#include "structure/pg_chart_detail.hpp"

#include <utility>

namespace uvlas::io::growth_detail {
// The caller charges the chain and validates its trial budget. Build the
// observations from the checked spectrum, never from a checkpoint's signs.
inline GrowthPoint observe(const TrackedSpectrum& point, const TrackedSpectrum* parent,
                           const FlutterTrack::Qualify& qualify,
                           const FlutterTrack::Confirm& confirm,
                           const FlutterTrack::ConfirmGroup& confirm_group,
                           structure::trace_detail::Work& work) {
    using namespace structure::chart_detail;
    const auto n = point.roots.size();
    if (!n || point.modes.size() != n || point.angles.size() != point.from_parent.size())
        throw numeric::Code::InvalidInput;
    if (point.trial.parent != (parent ? parent->trial.attempt : 0))
        throw numeric::Code::StaleGeneration;
    work.check(point.trial.step);
    work.check(point.trial.speed);
    if (point.trial.from)
        work.check(*point.trial.from);
    storage<GrowthObservation>(work, n, qualify ? 5 : 4);
    storage<GrowthLink>(work, point.from_parent.size());
    GrowthPoint next{point.trial, {}, {}};
    next.roots.reserve(point.roots.size());
    next.from_parent.reserve(point.from_parent.size());
    for (std::size_t j = 0; j < point.roots.size(); ++j) {
        work.charge();
        if (const auto& rates = point.roots[j].rates.principal) {
            work.check(rates->growth.lower);
            work.check(rates->growth.upper);
            work.check(rates->angular_frequency.lower);
            work.check(rates->angular_frequency.upper);
        }
        ModeQualification q{};
        if (qualify) {
            auto result = qualify(point, j);
            if (!result)
                throw result.error();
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
        work.reserve<std::size_t>(group.reference.size());
        work.reserve<std::size_t>(group.observed.size());
        bool confirmed = false;
        if (parent && angle == numeric::AngleDecision::Within &&
            group.reference.size() == group.observed.size()) {
            const auto n_members = group.reference.size();
            if (n_members == 1 && confirm) {
                auto result =
                    confirm(*parent, group.reference.front(), point, group.observed.front());
                if (!result)
                    throw result.error();
                confirmed = *result;
            } else if (n_members > 1 && confirm_group) {
                auto result = confirm_group(*parent, point, group);
                if (!result)
                    throw result.error();
                confirmed = *result;
            }
        }
        next.from_parent.push_back({group, angle, confirmed});
    }
    return next;
}
} // namespace uvlas::io::growth_detail
