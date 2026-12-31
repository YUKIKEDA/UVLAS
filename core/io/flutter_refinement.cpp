#include "io/flutter_refinement.hpp"

#include "io/external_detail.hpp"
#include "io/fingerprint_detail.hpp"
#include "io/si_read.hpp"
#include "structure/pg_trace_detail.hpp"

#include <algorithm>

namespace uvlas::io {
namespace {
using numeric::Code;
using Fields = std::vector<numeric::MassField>;
SourceDigest identity(const numeric::PairCheck& pair, RefinementAxis axis,
                      structure::trace_detail::Work& work) {
    fingerprint_detail::Fields f{work};
    f.frame("flutter-refinement-mode-v2");
    f.word(static_cast<std::uint64_t>(axis));
    f.word(static_cast<std::uint64_t>(pair.side));
    f.pair(pair.eigenvalue.real);
    f.pair(pair.eigenvalue.imag);
    f.real(pair.multiplier);
    f.word(pair.pivot);
    f.word(pair.vector.size());
    for (const auto& entry : pair.vector) {
        f.pair(entry.real);
        f.pair(entry.imag);
    }
    f.word(pair.diagonal.size());
    for (double d : pair.diagonal)
        f.real(d);
    const auto hash = f.hash.result();
    SourceDigest result{};
    std::copy_n(hash.data(), result.size(), result.begin());
    return result;
}
template <class T>
T take(numeric::Result<T>&& x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
struct Thresholds {
    Rational minimum;
    numeric::AngleLimit angle;
};
Thresholds thresholds(const RefinementPoint& p, ExactLimits each) {
    using namespace schema_detail;
    const auto analysis = field(ExternalAccess::root(p.input.catalog()), "analysis");
    const auto policy = field(field(analysis, "search"), "mode_association");
    const auto& rows = p.input.plate().input().data().quantities;
    const auto recipe = [&](NodeView n) -> const auto& {
        const auto it = std::ranges::lower_bound(rows, n.ordinal(), {}, &ConvertedQuantity::field);
        if (it == rows.end() || it->field != n.ordinal())
            throw Code::StaleGeneration;
        return it->original;
    };
    const auto mac = take(recipe(field(policy, "mac_minimum")).materialize(each));
    const auto n = field(policy, "subspace_angle_maximum");
    const auto& angle = recipe(n);
    auto units = angle.units();
    const auto convention = units.angle == Angle::degree ? numeric::AngularUnit::Degrees
                                                         : numeric::AngularUnit::Radians;
    if (units.angle != p.search.subspace_angle_maximum.original.units().angle)
        throw Code::StaleGeneration;
    units.angle = Angle::radian;
    const auto length = angle.source().size() + angle.divisor().size() + 1;
    auto magnitude = take(
        read_detail::read_value(n, units, angle.dimension(), {length, length, length, each.bits})
            .materialize(each));
    if (mac != p.search.mac_minimum || magnitude != p.search.angle_coefficient)
        throw Code::StaleGeneration;
    return {mac, {std::move(magnitude), convention}};
}
} // namespace

struct RefinementAccess {
    static Fields fields(const RefinementPoint& p, structure::trace_detail::Work& work) {
        const auto& t = p.point.trial;
        const auto& data = p.input.plate().input().data();
        if (!data.window || data.window->step != t.step || p.search.step != t.step ||
            data.speed != t.speed || data.branch != t.branch || !t.attempt ||
            data.source.digest != t.source || data.requirements.digest != t.requirements ||
            p.search.source.digest != t.source || p.search.requirements.digest != t.requirements ||
            !std::ranges::contains(p.search.covered_branches, t.branch) ||
            p.point.roots.size() != p.point.modes.size())
            throw Code::StaleGeneration;
        const auto& chart = p.input.plate().trial().chart.data();
        Fields result;
        work.reserve<numeric::MassField>(p.point.modes.size());
        result.reserve(p.point.modes.size());
        for (const auto& m : p.point.modes) {
            work.charge();
            const auto& pair = p.point.roots[result.size()].pair;
            if (m.source_ != t.source || m.requirements_ != t.requirements || m.speed_ != t.speed ||
                m.step_ != t.step || m.branch_ != t.branch || m.chart_ != chart.id ||
                m.stamp_ != pair.stamp || m.stamp_.generation != t.attempt ||
                m.stamp_ != p.point.modes.front().stamp_ || pair.side != numeric::PairSide::Right)
                throw Code::StaleGeneration;
            result.push_back(m.field());
        }
        return result;
    }
};
numeric::Result<RefinementMatch>
compare_displacements(RefinementPoint coarse, RefinementPoint fine, structure::PgTraceLimits cap,
                      checkpoint_detail::RequirementLimits rows, numeric::SubspaceLimits limits,
                      const std::stop_token& stop, RefinementAxis axis,
                      const numeric::RootGroup* selection) noexcept {
    return structure::trace_detail::attempt([&] {
        structure::trace_detail::Work work{cap, stop};
        work.charge();
        if (selection && !extraction_axis(axis))
            throw Code::InvalidInput;
        const auto n = selection ? selection->reference.size() : coarse.point.modes.size();
        if (!n || n != (selection ? selection->observed.size() : fine.point.modes.size()))
            throw Code::EigenCoverageUnresolved;
        if (n > limits.search.roots || n > limits.search.actions / n)
            throw Code::ResourceExceeded;
        const auto& a = coarse.point.trial;
        const auto& b = fine.point.trial;
        work.check(a.step);
        work.check(b.step);
        if (b.step <= 0 || a.branch != b.branch || a.speed != b.speed)
            throw Code::StaleGeneration;
        const auto left = RefinementAccess::fields(coarse, work);
        const auto right = RefinementAccess::fields(fine, work);
        const auto& l = *coarse.input.plate().input().data().window;
        const auto& r = *fine.input.plate().input().data().window;
        if (extraction_axis(axis)) {
            using namespace schema_detail;
            const auto settings = [&](const RefinementPoint& p) {
                const auto root = ExternalAccess::root(p.input.catalog());
                const auto eigen = field(field(root, "numerics"), "eigen");
                const auto requested = integer(field(eigen, "nev"));
                const auto space = integer(field(eigen, "ncv"));
                const auto size = p.point.roots.size();
                if (requested <= 0 || !std::in_range<std::size_t>(requested) ||
                    size < static_cast<std::size_t>(requested) ||
                    size - static_cast<std::size_t>(requested) > 1)
                    throw Code::StaleGeneration;
                return axis == RefinementAxis::RequestedRoots ? requested : space;
            };
            if (a.step != b.step || l.duration != r.duration || l.intervals != r.intervals ||
                a.attempt != b.attempt || a.parent != b.parent || a.from != b.from ||
                settings(coarse) >= settings(fine))
                throw Code::StaleGeneration;
        } else if (axis == RefinementAxis::Duration) {
            if (a.step != b.step || l.duration >= r.duration || l.intervals >= r.intervals)
                throw Code::StaleGeneration;
        } else if (axis != RefinementAxis::Step || a.step != 2 * b.step ||
                   l.duration != r.duration) {
            throw Code::StaleGeneration;
        }
        auto same = flutter_detail::same_refinement_problem(coarse, fine, cap, rows, stop, axis);
        if (!same)
            throw same.error();
        const auto threshold = thresholds(coarse, rows.each);
        (void)thresholds(fine, rows.each);
        work.reserve<numeric::RootGroup>(n);
        work.reserve<numeric::AngleDecision>(n);
        work.reserve<std::array<std::size_t, 2>>(n);
        RefinementMatch result;
        const auto match = [&](const Fields& x, const Fields& y) {
            return take(numeric::mass_mac_groups(x, y, threshold.minimum, limits.search,
                                                 limits.bits, stop));
        };
        const auto subset = [&](const Fields& all, const auto& indices, bool validate) {
            Fields selected;
            selected.reserve(indices.size());
            for (std::size_t i = 0; i < indices.size(); ++i) {
                work.charge();
                if (indices[i] >= all.size())
                    throw Code::InvalidInput;
                if (validate)
                    for (std::size_t j = 0; j < i; ++j) {
                        work.charge();
                        if (indices[i] == indices[j])
                            throw Code::InvalidInput;
                    }
                selected.push_back(all[indices[i]]);
            }
            return selected;
        };
        work.reserve<numeric::MassField>(n);
        work.reserve<numeric::MassField>(n);
        if (selection) {
            const auto x = subset(left, selection->reference, true);
            const auto y = subset(right, selection->observed, true);
            result.groups = match(x, y);
            for (auto& group : result.groups) {
                for (auto& i : group.reference)
                    i = selection->reference.at(i);
                for (auto& j : group.observed)
                    j = selection->observed.at(j);
                std::ranges::sort(group.reference);
                std::ranges::sort(group.observed);
            }
        } else
            result.groups = match(left, right);
        result.angles.reserve(result.groups.size());
        for (const auto& g : result.groups) {
            result.angles.push_back(take(numeric::subspace_angle(subset(left, g.reference, false),
                                                                 subset(right, g.observed, false),
                                                                 threshold.angle, limits, stop)));
        }
        return result;
    });
}
numeric::Result<StepComparison> compare_steps(RefinementPoint coarse, RefinementPoint fine,
                                              structure::PgTraceLimits cap,
                                              checkpoint_detail::RequirementLimits rows,
                                              numeric::SubspaceLimits limits,
                                              const std::stop_token& stop, RefinementAxis axis,
                                              const numeric::RootGroup* selection) noexcept {
    return structure::trace_detail::attempt([&] {
        auto match =
            take(compare_displacements(coarse, fine, cap, rows, limits, stop, axis, selection));
        structure::trace_detail::Work work{cap, stop};
        work.reserve<StepComparison::Source>(2);
        auto check = [&](const Rational& value) {
            work.check(value);
            // Charge retained rational payload in addition to the vector.
            for (const auto& word : {numerator(value), denominator(value)})
                work.reserve<boost::multiprecision::limb_type>(word.backend().size());
        };
        auto source = [&](const TrackedSpectrum& p) {
            for (const Rational* q :
                 {&p.trial.speed, &p.trial.step, p.trial.from ? &*p.trial.from : nullptr}) {
                if (!q)
                    continue;
                check(*q);
            }
            work.reserve<SourceDigest>(p.roots.size());
            StepComparison::Source key{p.trial, p.roots.front().pair.stamp, {}};
            key.identities.reserve(p.roots.size());
            for (const auto& root : p.roots)
                key.identities.push_back(identity(root.pair, axis, work));
            return key;
        };
        StepComparison out{std::move(match), {}, source(coarse.point), source(fine.point), axis};
        const auto growth_change =
            axis == RefinementAxis::Step ? numeric::half_step_growth : numeric::same_step_growth;
        const auto phase_change =
            axis == RefinementAxis::Step ? numeric::compare_half_step : numeric::compare_same_step;
        std::size_t count = 0;
        for (const auto& g : out.displacement.groups) {
            work.charge();
            if (g.reference.empty() || g.observed.empty() ||
                g.reference.size() > (out.pairs.max_size() - count) / g.observed.size() ||
                g.reference.size() > (limits.search.actions - count) / g.observed.size())
                throw Code::ResourceExceeded;
            const auto n = g.reference.size() * g.observed.size();
            work.reserve<RelativePhase>(n);
            count += n;
        }
        out.pairs.reserve(count);
        for (std::size_t k = 0; k < out.displacement.groups.size(); ++k) {
            const auto& g = out.displacement.groups[k];
            for (auto i : g.reference)
                for (auto j : g.observed) {
                    work.charge();
                    auto growth = growth_change(coarse.point.roots.at(i).pair.eigenvalue,
                                                fine.point.roots.at(j).pair.eigenvalue,
                                                coarse.point.trial.step, stop);
                    if (!growth && growth.error().code != Code::EigenCoverageUnresolved)
                        throw growth.error();
                    std::optional<numeric::RateInterval> delta;
                    if (growth) {
                        check(growth->lower);
                        check(growth->upper);
                        delta.emplace(std::move(*growth));
                    }
                    auto phase = phase_change(coarse.point.roots.at(i).pair.eigenvalue,
                                              fine.point.roots.at(j).pair.eigenvalue,
                                              coarse.point.trial.step, stop);
                    if (!phase) {
                        if (phase.error().code != Code::EigenCoverageUnresolved)
                            throw phase.error();
                        out.pairs.push_back({k, i, j, std::nullopt, std::move(delta)});
                        continue;
                    }
                    for (const auto* interval :
                         {&phase->angular_difference, &phase->coarse_hz, &phase->fine_hz}) {
                        check(interval->lower);
                        check(interval->upper);
                    }
                    out.pairs.push_back({k, i, j, std::move(*phase), std::move(delta)});
                }
        }
        return out;
    });
}
namespace {
using Work = structure::trace_detail::Work;
const RelativePhase& checked_pair(const StepComparison& steps, const TrackedSpectrum& coarse,
                                  const TrackedSpectrum& fine, std::size_t index, Work& work) {
    if (index >= steps.pairs.size())
        throw Code::InvalidInput;
    const auto& edge = steps.pairs[index];
    if (edge.group >= steps.displacement.groups.size())
        throw Code::StaleGeneration;
    const auto& g = steps.displacement.groups[edge.group];
    auto matches = [&](const TrackedSpectrum& point, const StepComparison::Source& saved,
                       std::size_t j, const auto& indices) {
        if (j >= point.roots.size() || point.trial != saved.trial ||
            point.roots[j].pair.stamp != saved.stamp ||
            saved.identities.size() != point.roots.size() ||
            saved.identities[j] != identity(point.roots[j].pair, steps.axis, work))
            return false;
        for (auto k : indices) {
            work.charge();
            if (k == j)
                return true;
        }
        return false;
    };
    if (!matches(coarse, steps.coarse_source, edge.coarse, g.reference) ||
        !matches(fine, steps.fine_source, edge.fine, g.observed))
        throw Code::StaleGeneration;

    return edge;
}
ModeGroupEvidence evidence(const auto& groups, const auto& angles, std::size_t index) {
    if (groups.size() != angles.size() || index >= groups.size())
        throw Code::StaleGeneration;
    const auto& group = groups[index];
    return {index, group.reference.size(), group.observed.size(), angles[index]};
}
std::optional<ModeGroupEvidence> speed_group(const TrackedSpectrum& from, std::size_t i,
                                             const TrackedSpectrum& to, std::size_t j, Work& work) {
    const auto& a = from.trial;
    const auto& b = to.trial;
    if (a.source != b.source || a.requirements != b.requirements || a.step != b.step ||
        a.branch != b.branch || b.parent != a.attempt || b.from != a.speed || a.speed >= b.speed ||
        a.attempt >= b.attempt)
        throw Code::StaleGeneration;
    std::optional<std::size_t> left, right;
    auto locate = [&](const auto& ids, std::size_t target, auto& hit, std::size_t k) {
        for (auto id : ids) {
            work.charge();
            if (id != target)
                continue;
            if (hit)
                throw Code::StaleGeneration;
            hit = k;
        }
    };
    for (std::size_t k = 0; k < to.from_parent.size(); ++k) {
        work.charge();
        const auto& g = to.from_parent[k];
        locate(g.reference, i, left, k);
        locate(g.observed, j, right, k);
    }
    if (!left || !right || to.from_parent.size() != to.angles.size())
        throw Code::StaleGeneration;
    if (left != right)
        return std::nullopt;
    return evidence(to.from_parent, to.angles, *left);
}
} // namespace

numeric::Result<RefinementTrend>
compare_three_levels(StepChoice first, StepChoice second, const TrackedSpectrum& coarse,
                     const TrackedSpectrum& middle, const TrackedSpectrum& fine,
                     structure::PgTraceLimits cap, const std::stop_token& stop) noexcept {
    return structure::trace_detail::attempt([&] {
        Work work{cap, stop};
        work.reserve<RefinementTrend>(1);
        const auto axis = first.comparison.axis;
        if (axis != second.comparison.axis ||
            (axis != RefinementAxis::Step && axis != RefinementAxis::Duration))
            throw Code::StaleGeneration;
        const auto& a = checked_pair(first.comparison, coarse, middle, first.pair, work);
        const auto& b = checked_pair(second.comparison, middle, fine, second.pair, work);
        const int k = axis == RefinementAxis::Step ? 2 : 1;
        const auto same_trial = [&](const FlutterTrial& t) {
            const auto& m = middle.trial;
            return t.attempt == m.attempt && t.parent == m.parent && t.from == m.from &&
                   t.speed == m.speed && t.branch == m.branch;
        };
        if (!same_trial(coarse.trial) || !same_trial(fine.trial) || a.fine != b.coarse ||
            coarse.trial.step != k * middle.trial.step || middle.trial.step != k * fine.trial.step)
            throw Code::StaleGeneration;
        using T = ChangeTrend;
        const auto classify = [&](const numeric::RateInterval& x, const numeric::RateInterval& y) {
            const auto sign = [&](const numeric::RateInterval& z) {
                work.check(z.lower);
                work.check(z.upper);
                if (z.lower > z.upper)
                    throw Code::InvalidInput;
                return z.lower > 0 ? 1 : z.upper < 0 ? -1 : z.lower == z.upper ? 0 : 2;
            };
            const int u = sign(x), v = sign(y);
            if (u == 2 || v == 2)
                return T::Unresolved;
            if (!u)
                return v ? T::Departed : T::Unchanged;
            if (!v)
                return T::Settled;
            if (u != v)
                return T::Reversed;
            if (x.lower > y.upper)
                return u > 0 ? T::Shrinking : T::Growing;
            if (x.upper < y.lower)
                return u > 0 ? T::Growing : T::Shrinking;
            return x.lower == x.upper && x == y ? T::Equal : T::Unresolved;
        };
        RefinementTrend result{T::Unresolved, T::Unresolved, {}};
        if (a.growth_difference && b.growth_difference)
            result.growth = classify(*a.growth_difference, *b.growth_difference);
        if (a.phase && b.phase) {
            const int p = a.phase->coarse_turns, q = b.phase->coarse_turns;
            if (p < -1 || p > 1 || q < -1 || q > 1)
                throw Code::InvalidInput;
            // Lifting the middle by q turns also lifts the coarse branch
            // by k*q turns. The angular differences themselves are invariant.
            result.turns.emplace(p + k * q, q);
            result.angular_frequency =
                classify(a.phase->angular_difference, b.phase->angular_difference);
        }
        return result;
    });
}

numeric::Result<RefinementEdge> compare_speed_edge(StepChoice parent, AcceptedPair from,
                                                   StepChoice child, AcceptedPair to,
                                                   structure::PgTraceLimits cap,
                                                   const std::stop_token& stop) noexcept {
    return structure::trace_detail::attempt([&] {
        Work work{cap, stop};
        work.reserve<RefinementEdge>(1);
        const auto axis = parent.comparison.axis;
        if (axis != child.comparison.axis ||
            (axis != RefinementAxis::Step && axis != RefinementAxis::Duration &&
             !extraction_axis(axis)))
            throw Code::StaleGeneration;
        const bool half = axis == RefinementAxis::Step;
        auto check = [&](StepChoice choice, AcceptedPair p) -> const RelativePhase& {
            const auto& a = p.coarse.trial;
            const auto& b = p.fine.trial;
            if (a.branch != b.branch || a.speed != b.speed || a.attempt != b.attempt ||
                a.parent != b.parent || a.from != b.from || a.step != (half ? 2 : 1) * b.step)
                throw Code::StaleGeneration;
            return checked_pair(choice.comparison, p.coarse, p.fine, choice.pair, work);
        };
        const auto& x = check(parent, from);
        const auto& y = check(child, to);
        const auto& u = parent.comparison.displacement;
        const auto& v = child.comparison.displacement;
        RefinementEdge result{evidence(u.groups, u.angles, x.group),
                              evidence(v.groups, v.angles, y.group)};
        const auto a = speed_group(from.coarse, x.coarse, to.coarse, y.coarse, work);
        const auto b = speed_group(from.fine, x.fine, to.fine, y.fine, work);
        if (a && b) {
            const auto roots = [](AcceptedPair point, const RelativePhase& r) {
                return numeric::StepMultipliers{point.coarse.roots.at(r.coarse).pair.eigenvalue,
                                                point.fine.roots.at(r.fine).pair.eigenvalue};
            };
            const auto loop = half ? numeric::compare_phase_loop : numeric::compare_duration_loop;
            auto phase = loop(roots(from, x), roots(to, y), stop);
            if (phase) {
                if (!x.phase || !y.phase || x.phase->coarse_turns != phase->parent_refinement ||
                    y.phase->coarse_turns != phase->child_refinement)
                    throw Code::StaleGeneration;
                result.phase = *phase;
            } else if (phase.error().code != Code::EigenCoverageUnresolved)
                throw phase.error();
        }
        // Both load results survive the call. Bound the combined workspace.
        const auto count = unsigned(a.has_value()) + unsigned(b.has_value());
        if (count) {
            cap.bytes = (cap.bytes - work.bytes) / count;
            cap.actions = (cap.actions - work.actions) / count;
            if (a)
                result.coarse.emplace(*a,
                                      take(compare_endpoint_loads(from.coarse, x.coarse, to.coarse,
                                                                  y.coarse, cap, stop)));
            if (b)
                result.fine.emplace(*b, take(compare_endpoint_loads(from.fine, x.fine, to.fine,
                                                                    y.fine, cap, stop)));
        }
        return result;
    });
}
numeric::Result<LoadComparison>
StepComparison::loads(const TrackedSpectrum& coarse, const TrackedSpectrum& fine, std::size_t index,
                      structure::PgTraceLimits cap, const std::stop_token& stop) const noexcept {
    return structure::trace_detail::attempt([&] {
        structure::trace_detail::Work work{cap, stop};
        work.charge();
        const auto& edge = checked_pair(*this, coarse, fine, index, work);
        cap.actions -= work.actions;
        return take(compare_endpoint_loads(coarse, edge.coarse, fine, edge.fine, cap, stop));
    });
}
} // namespace uvlas::io
