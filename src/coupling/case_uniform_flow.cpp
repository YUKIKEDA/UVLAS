#include "case_uniform_flow.hpp"

#include "case_flow_series_private.hpp"
#include "io/si_exact_words.hpp"

#include <limits>
#include <type_traits>
#include <utility>

namespace uvlas::coupling::detail {
namespace a = aero::detail;
namespace p = a::pchip;
namespace s = io::schema;
using p::RationalView;

namespace {
constexpr auto preparation = core::Operation::PrepareModel;
constexpr auto evaluation = core::Operation::EvaluateAero;
constexpr auto index_max = static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max());
constexpr std::size_t xyz = 3;
constexpr std::array<std::uint32_t, 1> canonical_one{1};
constexpr RationalView canonical_zero{0, {}, canonical_one};
constexpr io::SchemaDimension seconds{{0, 0, 1, 0}};
constexpr io::SchemaDimension velocity{{1, 0, -1, 0}};
using enum core::FailureCode;

template <class T>
T take(core::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}

[[noreturn]] void fail(core::FailureCode code, core::Operation operation,
                       core::FailureDetails details) {
    throw core::Failure{code, operation, details};
}

template <class T, class Call>
core::Result<T> guarded(core::Operation operation, core::FailureDetails details,
                        Call call) noexcept {
    return core::guard_entry(operation, InvalidInput, details, [&]() -> core::Result<T> {
        try {
            return call();
        } catch (const core::Failure& error) {
            return std::unexpected(error);
        }
    });
}

std::uint64_t add_count(std::uint64_t left, std::uint64_t right, core::FailureDetails details) {
    if (left > index_max || right > index_max - left)
        fail(ResourceExceeded, preparation, details);
    return left + right;
}

std::uint64_t components(std::uint64_t rows, std::size_t columns, core::FailureDetails details) {
    if (rows > index_max / columns)
        fail(ResourceExceeded, preparation, details);
    return rows * columns;
}

struct SeriesSize {
    std::uint64_t imported_recipes;
    std::uint64_t provider_slots;
};

struct TimeWindowFields {
    decltype(s::TimeInterval::start) begin, end;
};

using TimeWindow = std::variant<TimeWindowFields, CaseUniformTimeWindow>;

std::optional<TimeWindowFields> transient_window(const s::Case& root,
                                                 core::FailureDetails details) {
    const auto analysis = root.analysis.record();
    if (const auto* transient = std::get_if<s::AnalysisTransient>(&analysis)) {
        const auto count = transient->intervals.size();
        if (count == 0)
            fail(InvalidInput, preparation, details);
        if (count > index_max)
            fail(ResourceExceeded, preparation, details);
        const auto begin = take(transient->intervals.at(0)).record().start;
        const auto end =
            take(transient->intervals.at(static_cast<core::Index>(count - 1))).record().end;
        return TimeWindowFields{begin, end};
    }
    return std::nullopt;
}

TimeWindow window_for(const s::Case& root, std::optional<CaseUniformTimeWindow> supplied,
                      core::FailureDetails details) {
    if (const auto inferred = transient_window(root, details))
        return *inferred;
    if (!supplied)
        fail(Unsupported, preparation, details);
    return *supplied;
}

/// Holds every exact SI recipe result until the velocity provider copies or retains it.
class SiSeries {
public:
    SiSeries(const io::SiCase& source, SeriesSize size, const CaseUniformFlowLimits& limits,
             core::ResourcePlan& memory, const std::stop_token& stop, core::FailureDetails details)
        : source_(source),
          limits_(limits.conversion),
          memory_(memory),
          stop_(stop),
          details_(details) {
        constexpr auto element_bytes = sizeof(io::detail::SiRationalWords) + sizeof(RationalView);
        check_stop();
        if (size.imported_recipes > limits.maximum_exact_numbers ||
            size.provider_slots > memory.remaining_bytes() / element_bytes)
            fail(ResourceExceeded, preparation, details_);
        const auto count = static_cast<core::Index>(size.provider_slots);
        values_ = take(memory_.allocate<io::detail::SiRationalWords>(count, preparation));
        check_stop();
        records_ = take(memory_.allocate<RationalView>(count, preparation));
    }

    template <class Field>
    structure::ExactRational number(Field field, const io::SchemaDimension& expected) {
        check_stop();
        const auto quantity = take(source_.quantity(field));
        if (quantity.recipe.dimensions.exponents != expected.exponents)
            fail(InvalidInput, preparation, details_);
        return take(io::materialize_rational(quantity.recipe, limits_, memory_));
    }

    void check_coverage(const structure::ExactRational& lower,
                        const structure::ExactRational& upper, const TimeWindowFields& required) {
        const auto compare = [&](auto field, const structure::ExactRational& bound) {
            const auto endpoint = number(field, seconds);
            check_stop();
            return take(endpoint.compare(bound, limits_, memory_));
        };
        if (compare(required.begin, lower) < 0 || compare(required.end, upper) > 0)
            fail(InvalidInput, preparation, details_);
    }

    RationalView retain(const structure::ExactRational& exact) {
        check_stop();
        if (cursor_ == records_.values().size())
            fail(ResourceExceeded, preparation, details_);
        auto& owned = values_.values()[cursor_];
        owned = take(io::detail::copy_rational_words(exact, memory_, stop_));
        const auto words = owned.view();
        const RationalView result{words.sign, words.numerator, words.denominator};
        records_.values()[cursor_++] = result;
        return result;
    }

    template <class Field>
    RationalView read(Field field, const io::SchemaDimension& expected) {
        return retain(number(field, expected));
    }

    template <class Array>
    std::span<const RationalView> sequence(Array array, const io::SchemaDimension& expected) {
        const auto start = cursor_;
        for (std::uint64_t i = 0; i < array.size(); ++i)
            (void)read(take(array.at(static_cast<core::Index>(i))), expected);
        return records_.values().subspan(start, cursor_ - start);
    }

    template <class Array>
    std::array<RationalView, xyz> row(Array array, std::size_t columns,
                                      const io::SchemaDimension& dimension) {
        if (array.size() != columns)
            fail(InvalidInput, preparation, details_);
        std::array<RationalView, xyz> result{};
        for (std::size_t i = 0; i < columns; ++i)
            result[i] = read(take(array.at(static_cast<core::Index>(i))), dimension);
        for (std::size_t i = columns; i < xyz; ++i) {
            if (cursor_ == records_.values().size())
                fail(ResourceExceeded, preparation, details_);
            result[i] = canonical_zero;
            records_.values()[cursor_++] = canonical_zero;
        }
        return result;
    }

    template <class Array>
    std::span<const RationalView> grid(Array array, std::size_t columns,
                                       const io::SchemaDimension& dimension) {
        const auto start = cursor_;
        for (std::uint64_t i = 0; i < array.size(); ++i)
            (void)row(take(array.at(static_cast<core::Index>(i))), columns, dimension);
        return records_.values().subspan(start, cursor_ - start);
    }

private:
    void check_stop() const {
        if (stop_.stop_requested())
            fail(Cancelled, preparation, details_);
    }

    const io::SiCase& source_;
    const structure::ExactLimits& limits_;
    core::ResourcePlan& memory_;
    const std::stop_token& stop_;
    core::FailureDetails details_;
    core::PlannedBuffer<io::detail::SiRationalWords> values_;
    core::PlannedBuffer<RationalView> records_;
    std::size_t cursor_ = 0;
};

using BoundaryPolicy = decltype(p::BoundaryRequest::policy);
using Outside = decltype(s::TimeSeriesPchip::outside.record());

BoundaryPolicy outside_policy(const Outside& outside, SiSeries& values) {
    if (const auto* period = std::get_if<s::OutsidePeriodic>(&outside))
        return p::PeriodicBoundary{values.read(period->period, seconds)};
    const auto tag = std::get<s::OutsideRejectHold>(outside).kind.selected();
    if (tag == decltype(tag)::ItemHold)
        return p::HoldBoundary{};
    return p::RejectBoundary{};
}

CaseUniformTimeWindow canonical_window(const TimeWindow& source, SiSeries& values) {
    if (const auto* typed = std::get_if<TimeWindowFields>(&source))
        return {values.read(typed->begin, seconds), values.read(typed->end, seconds)};
    return std::get<CaseUniformTimeWindow>(source);
}

struct ImportContext {
    const io::SiCase& source;
    const s::Case& root;
    const decltype(s::FlowKnown::events)* events;
    p::PchipInputStamp stamp;
    std::optional<CaseUniformTimeWindow> window;
    a::UniformFlowWorkspace& workspace;
    const CaseUniformFlowLimits& limits;
    core::ResourcePlan& memory;
    const std::stop_token& stop;
    core::FailureDetails details;
    std::size_t columns = xyz;
    io::SchemaDimension dimension = velocity;

    [[nodiscard]] a::UniformFlowReady prepare(const a::UniformFlowInput& request) const {
        return take(
            a::prepare_uniform_flow(request, workspace, limits.flow, memory, stop, details));
    }

    [[nodiscard]] std::uint64_t event_count() const noexcept {
        return events == nullptr ? 0 : events->size();
    }

    [[nodiscard]] std::span<const RationalView> read_events(SiSeries& values) const {
        if (events == nullptr)
            return {};
        return values.sequence(*events, seconds);
    }

    [[nodiscard]] SeriesSize series_size(std::uint64_t common, std::uint64_t sample_rows,
                                         std::uint64_t comparisons = 0) const {
        // A scalar file supplies one recipe per row. The provider still takes
        // three slots, with two exact zero channels added internally.
        const auto retained_recipes =
            add_count(common, components(sample_rows, columns, details), details);
        return {add_count(retained_recipes, comparisons, details),
                add_count(common, components(sample_rows, xyz, details), details)};
    }

    template <class Series>
    a::UniformFlowReady operator()(const Series& series) const {
        if constexpr (std::is_same_v<Series, s::TimeSeriesConstant>) {
            SiSeries values{source, series_size(event_count(), 1), limits, memory, stop, details};
            const auto declared = read_events(values);
            return prepare({stamp, declared,
                            a::ConstantUniformFlow{values.row(series.value, columns, dimension)}});
        } else if constexpr (std::is_same_v<Series, s::TimeSeriesPolynomial>) {
            const auto required = transient_window(root, details);
            const auto size = series_size(add_count(event_count(), 4, details),
                                          series.coefficients.size(), required ? 2U : 0U);
            SiSeries values{source, size, limits, memory, stop, details};
            const auto domain = [&] {
                const auto lower = values.number(take(series.domain.at(0)), seconds);
                const auto upper = values.number(take(series.domain.at(1)), seconds);
                if (required)
                    values.check_coverage(lower, upper, *required);
                return std::pair{values.retain(lower), values.retain(upper)};
            }();
            const auto declared = read_events(values);
            return prepare({stamp, declared,
                            a::PolynomialUniformFlow{
                                values.read(series.origin, seconds),
                                values.read(series.scale, seconds), domain.first, domain.second,
                                values.grid(series.coefficients, columns, dimension)}});
        } else if constexpr (std::is_same_v<Series, s::TimeSeriesPchip>) {
            const auto requested = window_for(root, window, details);
            const auto outside = series.outside.record();
            auto common = add_count(event_count(), series.times.size(), details);
            if (std::holds_alternative<TimeWindowFields>(requested))
                common = add_count(common, 2, details);
            if (std::holds_alternative<s::OutsidePeriodic>(outside))
                common = add_count(common, 1, details);
            SiSeries values{source, series_size(common, series.values.size()), limits, memory, stop,
                            details};
            const auto declared = read_events(values);
            const auto times = values.sequence(series.times, seconds);
            const auto samples = values.grid(series.values, columns, dimension);
            const auto interval = canonical_window(requested, values);
            const auto policy = outside_policy(outside, values);
            return prepare({stamp, declared,
                            a::PchipUniformFlow{{times, samples, xyz},
                                                {interval.begin, interval.end, policy}}});
        } else {
            fail(Unsupported, preparation, details);
        }
    }
};

template <class Call>
auto with_current(const CaseUniformFlowReady& field, const CaseUniformFlowReady& current,
                  CaseUniformFlowQuery request, p::CurveLimits limits, const std::stop_token& stop,
                  core::FailureDetails details, Call call) {
    const auto source = take(field.uniform().input());
    const auto expected = take(current.uniform().input());
    if (request.stamp != source.stamp || request.stamp != expected.stamp ||
        source.series.index() != expected.series.index())
        fail(StaleGeneration, evaluation, details);
    a::UniformFlowQuery query{request.stamp, request.time, request.side};
    if (std::holds_alternative<a::PchipUniformFlow>(expected.series)) {
        const auto owned = take(current.uniform().retain_pchip_input());
        query.expected_pchip.emplace(owned);
        return call(query, limits, std::uint64_t{0});
    }
    const auto checked = take(a::match_uniform_formula_input(
        field.uniform(), current.uniform(), limits.arithmetic.steps, stop, details));
    limits.arithmetic.steps -= checked;
    return call(query, limits, checked);
}

} // namespace

namespace case_flow_detail {
struct Builder {
    static CaseUniformFlowReady prepare(const io::SiCase& source, p::PchipInputStamp stamp,
                                        std::optional<CaseUniformTimeWindow> window,
                                        a::UniformFlowWorkspace& workspace,
                                        const CaseUniformFlowLimits& limits,
                                        core::ResourcePlan& memory, const std::stop_token& stop,
                                        core::FailureDetails details) {
        if (stop.stop_requested())
            fail(Cancelled, preparation, details);
        const auto schema = take(source.source_case());
        const auto root = take(schema.get().root());
        const auto flow = root.flow.record();
        const auto* known = std::get_if<s::FlowKnown>(&flow);
        if (!known || !std::holds_alternative<s::GustNone>(known->gust.record()))
            fail(Unsupported, preparation, details);
        const ImportContext session{source,    root,   &known->events, stamp, window,
                                    workspace, limits, memory,         stop,  details};
        return CaseUniformFlowReady{std::visit(session, known->uniform.record())};
    }

    static KnownSeries prepare_known(const io::SiCase& source, p::PchipInputStamp stamp,
                                     std::optional<CaseUniformTimeWindow> window,
                                     a::UniformFlowWorkspace& workspace,
                                     const CaseUniformFlowLimits& limits,
                                     core::ResourcePlan& memory, const std::stop_token& stop,
                                     core::FailureDetails details) {
        if (stop.stop_requested())
            fail(Cancelled, preparation, details);
        const auto schema = take(source.source_case());
        const auto root = take(schema.get().root());
        const auto flow = root.flow.record();
        const auto* known = std::get_if<s::FlowKnown>(&flow);
        if (known == nullptr)
            fail(Unsupported, preparation, details);
        ImportContext session{source,    root,   &known->events, stamp, window,
                              workspace, limits, memory,         stop,  details};
        CaseUniformFlowReady ambient{std::visit(session, known->uniform.record())};
        const auto gust = known->gust.record();
        std::optional<CaseUniformFlowReady> amplitude;
        if (const auto* sine = std::get_if<s::GustSine>(&gust)) {
            // Reuse the qualified time-curve engine with two exact zero channels.
            session.columns = 1;
            amplitude.emplace(CaseUniformFlowReady{std::visit(session, sine->amplitude.record())});
        }
        return {std::move(ambient), std::move(amplitude)};
    }

    static CasePrescribedWakeReady
    prepare_prescribed(const io::SiCase& source, p::PchipInputStamp stamp,
                       std::optional<CaseUniformTimeWindow> window,
                       a::UniformFlowWorkspace& workspace, const CaseUniformFlowLimits& limits,
                       core::ResourcePlan& memory, const std::stop_token& stop,
                       core::FailureDetails details) {
        if (stop.stop_requested())
            fail(Cancelled, preparation, details);
        const auto schema = take(source.source_case());
        const auto root = take(schema.get().root());
        const auto wake = std::visit([](const auto& analysis) { return analysis.wake.record(); },
                                     root.analysis.record());
        const auto* active = std::get_if<s::WakeActive>(&wake);
        if (active == nullptr)
            fail(Unsupported, preparation, details);
        const auto convection = active->convection.record();
        const auto* prescribed = std::get_if<s::ConvectionPrescribed>(&convection);
        if (prescribed == nullptr)
            fail(Unsupported, preparation, details);
        const ImportContext session{source,    root,   nullptr, stamp, window,
                                    workspace, limits, memory,  stop,  details};
        return CasePrescribedWakeReady{
            CaseUniformFlowReady{std::visit(session, prescribed->velocity.record())}};
    }

    static CaseUniformFlowReady
    prepare_acceleration(const io::SiCase& source, decltype(s::LoadGravity::acceleration) series,
                         p::PchipInputStamp stamp, a::UniformFlowWorkspace& workspace,
                         const CaseUniformFlowLimits& limits, core::ResourcePlan& memory,
                         const std::stop_token& stop) {
        const auto schema = take(source.source_case());
        const auto root = take(schema.get().root());
        constexpr io::SchemaDimension acceleration{{1, 0, -2, 0}};
        const ImportContext session{source, root,   nullptr, stamp, std::nullopt, workspace,
                                    limits, memory, stop,    {},    xyz,          acceleration};
        return CaseUniformFlowReady{std::visit(session, series.record())};
    }

    [[nodiscard]] static const CaseUniformFlowReady&
    provider(const CasePrescribedWakeReady& field) noexcept {
        return field.provider_;
    }
    [[nodiscard]] static CasePrescribedWakeEvaluation
    prescribed(CaseUniformFlowEvaluation&& value) noexcept {
        return CasePrescribedWakeEvaluation{std::move(value)};
    }
    [[nodiscard]] static CasePrescribedWakeSnapshot
    prescribed(a::UniformFlowSnapshot&& value) noexcept {
        return CasePrescribedWakeSnapshot{std::move(value)};
    }
    [[nodiscard]] static const a::UniformFlowSnapshot&
    snapshot(const CasePrescribedWakeSnapshot& saved) noexcept {
        return saved.snapshot_;
    }
    [[nodiscard]] static CasePrescribedWakeReady prescribed(CaseUniformFlowReady&& value) noexcept {
        return CasePrescribedWakeReady{std::move(value)};
    }

    static CaseUniformFlowReady restore(const a::UniformFlowSnapshotView& saved,
                                        const CaseUniformFlowReady& current,
                                        a::UniformFlowWorkspace& workspace, p::CurveLimits limits,
                                        core::ResourcePlan& memory, const std::stop_token& stop,
                                        core::FailureDetails details) {
        return CaseUniformFlowReady{take(a::restore_uniform_flow(
            saved, current.uniform(), workspace, limits, memory, stop, details))};
    }
};
} // namespace case_flow_detail

core::Result<case_flow_detail::KnownSeries> case_flow_detail::prepare_known_series(
    const io::SiCase& source, p::PchipInputStamp stamp, std::optional<CaseUniformTimeWindow> window,
    a::UniformFlowWorkspace& workspace, const CaseUniformFlowLimits& limits,
    core::ResourcePlan& memory, const std::stop_token& stop,
    core::FailureDetails details) noexcept {
    return guarded<KnownSeries>(preparation, details, [&] {
        return Builder::prepare_known(source, stamp, window, workspace, limits, memory, stop,
                                      details);
    });
}

core::Result<CaseUniformFlowReady> case_flow_detail::prepare_acceleration_series(
    const io::SiCase& source, decltype(s::LoadGravity::acceleration) series,
    p::PchipInputStamp stamp, a::UniformFlowWorkspace& workspace,
    const CaseUniformFlowLimits& limits, core::ResourcePlan& memory,
    const std::stop_token& stop) noexcept {
    return guarded<CaseUniformFlowReady>(preparation, {}, [&] {
        return Builder::prepare_acceleration(source, series, stamp, workspace, limits, memory,
                                             stop);
    });
}

CaseUniformFlowReady::CaseUniformFlowReady(a::UniformFlowReady flow) noexcept
    : flow_(std::move(flow)) {}

const a::UniformFlowReady& CaseUniformFlowReady::uniform() const& noexcept {
    return flow_;
}

core::Result<CaseUniformFlowReady>
prepare_case_uniform_flow(const io::SiCase& source, p::PchipInputStamp stamp,
                          std::optional<CaseUniformTimeWindow> window,
                          a::UniformFlowWorkspace& workspace, const CaseUniformFlowLimits& limits,
                          core::ResourcePlan& memory, const std::stop_token& stop,
                          core::FailureDetails details) noexcept {
    return guarded<CaseUniformFlowReady>(preparation, details, [&] {
        return case_flow_detail::Builder::prepare(source, stamp, window, workspace, limits, memory,
                                                  stop, details);
    });
}

core::Result<p::CurveAdmission>
forecast_case_uniform_flow(const CaseUniformFlowReady& field, const CaseUniformFlowReady& current,
                           CaseUniformFlowQuery query, p::CurveLimits limits,
                           const std::stop_token& stop, core::FailureDetails details) noexcept {
    return guarded<p::CurveAdmission>(evaluation, details, [&] {
        return with_current(
            field, current, query, limits, stop, details,
            [&](a::UniformFlowQuery request, p::CurveLimits remaining, std::uint64_t compared) {
                auto report = take(a::forecast_uniform_flow_evaluation(field.uniform(), request,
                                                                       remaining, stop, details));
                report.reserved_steps += compared;
                return report;
            });
    });
}

core::Result<CaseUniformFlowEvaluation>
evaluate_case_uniform_flow(const CaseUniformFlowReady& field, const CaseUniformFlowReady& current,
                           CaseUniformFlowQuery query, a::UniformFlowWorkspace& workspace,
                           p::CurveLimits limits, core::ResourcePlan& memory,
                           const std::stop_token& stop, core::FailureDetails details) noexcept {
    return guarded<CaseUniformFlowEvaluation>(evaluation, details, [&] {
        return with_current(
            field, current, query, limits, stop, details,
            [&](a::UniformFlowQuery request, p::CurveLimits remaining, std::uint64_t compared) {
                auto jet = take(a::evaluate_uniform_flow(field.uniform(), request, workspace,
                                                         remaining, memory, stop, details));
                const auto used = compared + jet.used_steps();
                return CaseUniformFlowEvaluation{std::move(jet), used, request.side};
            });
    });
}

core::Result<a::UniformFlowSnapshot>
snapshot_case_uniform_flow(const CaseUniformFlowReady& field, a::UniformFlowWorkspace& workspace,
                           p::CurveLimits limits, core::ResourcePlan& memory,
                           const std::stop_token& stop, core::FailureDetails details) noexcept {
    return a::snapshot_uniform_flow(field.uniform(), workspace, limits, memory, stop, details);
}

core::Result<CaseUniformFlowReady>
restore_case_uniform_flow(const a::UniformFlowSnapshotView& saved,
                          const CaseUniformFlowReady& current, a::UniformFlowWorkspace& workspace,
                          p::CurveLimits limits, core::ResourcePlan& memory,
                          const std::stop_token& stop, core::FailureDetails details) noexcept {
    return guarded<CaseUniformFlowReady>(evaluation, details, [&] {
        return case_flow_detail::Builder::restore(saved, current, workspace, limits, memory, stop,
                                                  details);
    });
}

core::Result<CasePrescribedWakeReady>
prepare_case_prescribed_wake(const io::SiCase& source, p::PchipInputStamp stamp,
                             std::optional<CaseUniformTimeWindow> window,
                             a::UniformFlowWorkspace& workspace,
                             const CaseUniformFlowLimits& limits, core::ResourcePlan& memory,
                             const std::stop_token& stop, core::FailureDetails details) noexcept {
    return guarded<CasePrescribedWakeReady>(preparation, details, [&] {
        return case_flow_detail::Builder::prepare_prescribed(source, stamp, window, workspace,
                                                             limits, memory, stop, details);
    });
}

core::Result<p::CurveAdmission>
forecast_case_prescribed_wake(const CasePrescribedWakeReady& field,
                              const CasePrescribedWakeReady& current, CaseUniformFlowQuery query,
                              p::CurveLimits limits, const std::stop_token& stop,
                              core::FailureDetails details) noexcept {
    using B = case_flow_detail::Builder;
    return forecast_case_uniform_flow(B::provider(field), B::provider(current), query, limits, stop,
                                      details);
}

core::Result<CasePrescribedWakeEvaluation>
evaluate_case_prescribed_wake(const CasePrescribedWakeReady& field,
                              const CasePrescribedWakeReady& current, CaseUniformFlowQuery query,
                              a::UniformFlowWorkspace& workspace, p::CurveLimits limits,
                              core::ResourcePlan& memory, const std::stop_token& stop,
                              core::FailureDetails details) noexcept {
    using B = case_flow_detail::Builder;
    return guarded<CasePrescribedWakeEvaluation>(evaluation, details, [&] {
        return B::prescribed(
            take(evaluate_case_uniform_flow(B::provider(field), B::provider(current), query,
                                            workspace, limits, memory, stop, details)));
    });
}

core::Result<CasePrescribedWakeSnapshot>
snapshot_case_prescribed_wake(const CasePrescribedWakeReady& field,
                              a::UniformFlowWorkspace& workspace, p::CurveLimits limits,
                              core::ResourcePlan& memory, const std::stop_token& stop,
                              core::FailureDetails details) noexcept {
    using B = case_flow_detail::Builder;
    return guarded<CasePrescribedWakeSnapshot>(evaluation, details, [&] {
        return B::prescribed(take(snapshot_case_uniform_flow(B::provider(field), workspace, limits,
                                                             memory, stop, details)));
    });
}

core::Result<CasePrescribedWakeReady> restore_case_prescribed_wake(
    const CasePrescribedWakeSnapshot& saved, const CasePrescribedWakeReady& current,
    a::UniformFlowWorkspace& workspace, p::CurveLimits limits, core::ResourcePlan& memory,
    const std::stop_token& stop, core::FailureDetails details) noexcept {
    using B = case_flow_detail::Builder;
    return guarded<CasePrescribedWakeReady>(evaluation, details, [&] {
        const auto view = take(B::snapshot(saved).view());
        return B::prescribed(take(restore_case_uniform_flow(view, B::provider(current), workspace,
                                                            limits, memory, stop, details)));
    });
}

} // namespace uvlas::coupling::detail
