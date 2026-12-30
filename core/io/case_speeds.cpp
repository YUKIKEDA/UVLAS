#include "io/case_speeds.hpp"

#include "io/external_detail.hpp"
#include "io/speed_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>

namespace uvlas::io {
namespace {
using numeric::Code;
using numeric::Failure;
using Z = boost::multiprecision::cpp_int;
template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
// Reserve space for all three squared ratios, their sum, fixed-point
// extraction and the final two-word error. check_si_error also bounds
// the products involving the three independent SI requirements.
void bound(const Rational& x, ExactLimits limits) {
    const auto bits = limits.bits / 32;
    if (bits < 192 || boost::multiprecision::msb(denominator(x)) >= bits ||
        (x != 0 && boost::multiprecision::msb(abs(numerator(x))) >= bits))
        throw Failure(Code::ResourceExceeded, "speed.bits");
}
} // namespace

aero::Position speed_detail::wind(const PlateFields& fields, const FieldCatalog& catalog,
                                  const Rational& speed, ExactLimits limits,
                                  Rational* projection_gap) {
    using namespace schema_detail;
    bound(speed, limits);
    if (speed <= 0)
        throw Failure(Code::InvalidInput, "speed.value");
    if (!fields.free_transport)
        throw Failure(Code::Unsupported, "speed.free");
    // Recover the Case direction even when the caller already prepared
    // another speed. Rescaling a previously rounded wind can rotate it.
    const auto values =
        field(field(field(ExternalAccess::root(catalog), "flow"), "uniform"), "value");
    auto node = values.first();
    structure::PgTriple direction{};
    std::array<const ConvertedQuantity*, 3> entries{};
    for (unsigned k = 0; k < 3; ++k) {
        if (!node)
            throw Failure(Code::InvalidInput, "speed.axis");
        const auto it = std::ranges::lower_bound(fields.quantities, node->ordinal(), {},
                                                 &ConvertedQuantity::field);
        if (it == fields.quantities.end() || it->field != node->ordinal())
            throw Failure(Code::StaleGeneration, "speed.axis");
        entries[k] = &*it;
        direction[k] = take(it->original.materialize(limits));
        node = node->next();
    }
    Rational largest{};
    for (const auto& x : direction) {
        bound(x, limits);
        if (abs(x) > largest)
            largest = abs(x);
    }
    if (!largest)
        throw Failure(Code::Unsupported, "speed.direction");
    Rational square{};
    for (auto& x : direction) {
        x /= largest;
        square += x * x;
    }
    // sqrt(square) in [1,sqrt(3)]. Keep rational directions exact if
    // possible, otherwise enclose the radical before taking a reciprocal.
    Rational lo(sqrt(numerator(square)), sqrt(denominator(square))), hi = lo;
    if (lo * lo != square) {
        const Z scale = Z(1) << 192;
        const Z integer = (numerator(square) << 384) / denominator(square);
        const Z root = sqrt(integer);
        lo = Rational(root, scale);
        hi = Rational(root + 1, scale);
    }
    Rational total{};
    aero::Position result{};
    for (unsigned k = 0; k < 3; ++k) {
        const auto* it = entries[k];
        Rational a = direction[k] * speed / lo, b = direction[k] * speed / hi;
        if (a > b)
            std::swap(a, b);
        const Rational center = (a + b) / 2;
        const auto high = center.convert_to<double>();
        if (!std::isfinite(high))
            throw Failure(Code::PrecisionUnresolved, "speed.wind");
        const Rational tail = center - Rational(high);
        const auto low = tail.convert_to<double>();
        const Rational represented = Rational(high) + Rational(low);
        if (center != 0 && represented == 0)
            throw Failure(Code::PrecisionUnresolved, "speed.underflow");
        const Rational gap =
            std::max(Rational(abs(a - represented)), Rational(abs(b - represented)));
        const auto dimension = it->original.dimension();
        const auto checked = check_si_error(dimension, a, b, gap,
                                            {dimension, take(it->scale.materialize(limits)),
                                             take(it->absolute.materialize(limits)),
                                             take(it->relative.materialize(limits))},
                                            limits.bits);
        if (!checked) {
            auto error = checked.error();
            error.component = k;
            throw error;
        }
        result[k] = {high, low};
        if (projection_gap) {
            total += gap;
            // The final sum needs no reservation for another normalization.
            if (boost::multiprecision::msb(denominator(total)) >= limits.bits ||
                (total != 0 && boost::multiprecision::msb(abs(numerator(total))) >= limits.bits))
                throw Failure(Code::ResourceExceeded, "speed.gap");
        }
    }
    if (projection_gap)
        *projection_gap = std::move(total);
    return result;
}
aero::Position speed_detail::project(PlateFields& fields, const FieldCatalog& catalog,
                                     const Rational& speed, ExactLimits limits) {
    Rational gap{};
    const auto result = wind(fields, catalog, speed, limits, &gap);
    fields.projected_wind_gap = std::move(gap);
    for (unsigned k = 0; k < 3; ++k)
        fields.wind[k] = Rational(result[k].hi) + Rational(result[k].lo);
    fields.transport = fields.wind;
    fields.speed = speed;
    return result;
}
numeric::Result<void> ExtractAtSpeed::visit(const Rational& speed, const structure::PgTriple&,
                                            CaseHistory& point,
                                            const std::stop_token& stop) noexcept {
    failure_.reset();
    const auto k = point.endpoint_key();
    const auto& p = policy_;
    const numeric::EigenStamp stamp{k.model,    k.trial,     k.generation, p.layout,
                                    p.scale_id, p.precision, p.transform,  p.backend};
    auto batch = point.extract(p.scales, p.projection_limit,
                               {stamp, p.nev, p.ncv, p.iterations, p.tolerance, p.initial},
                               p.limits, quota_, stop);
    if (!batch) {
        failure_ = batch.error();
        return std::unexpected(failure_->cause);
    }
    return sink_.accept(speed, point, std::move(*batch), stop);
}
numeric::Result<numeric::ExecutionRecord>
run_case_speeds(std::span<const std::byte> source, std::span<const std::byte> si,
                const StaticInputLimits& input, SpeedGrid grid, coupled::transfer::Key first,
                const StaticRunLimits& limits, const coupled::j1::TransientControls& controls,
                HistoryVisitor& visitor, const std::stop_token& stop) noexcept try {
    const auto start = numeric::ExecutionBudget::Clock::now();
    const auto speeds = grid.metres_per_second;
    if (speeds.empty())
        throw Failure(Code::InvalidInput, "speed.empty");
    if (speeds.size() > grid.maximum_points ||
        speeds.size() - 1 > std::numeric_limits<std::uint64_t>::max() - first.generation)
        throw Failure(Code::ResourceExceeded, "speed.points");
    const Rational* previous = nullptr;
    for (const auto& speed : speeds) {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "speed.grid");
        bound(speed, input.plate.each.exact);
        if (speed == 0)
            throw Failure(Code::Unsupported, "speed.zero_free_wake_seed");
        if (speed < 0 || (previous && *previous >= speed))
            throw Failure(Code::InvalidInput, "speed.order");
        previous = &speed;
    }
    numeric::ExecutionRecord total{};
    std::optional<std::pair<SourceDigest, SourceDigest>> identities;
    for (std::size_t i = 0; i < speeds.size(); ++i) {
        auto key = first;
        key.generation += i;
        auto point = take(speed_detail::prepare(source, si, input,
                                                {speeds[i], start, total.spent.iterations}, stop));
        const auto& fields = point.equilibrium().plate().input().data();
        const auto current = std::pair{fields.source.digest, fields.requirements.digest};
        if (identities && *identities != current)
            throw Failure(Code::StaleGeneration, "speed.source");
        identities = current;
        const auto wind = fields.wind;
        auto history = take(CaseHistory::prepare(std::move(point), key, limits, controls, stop));
        auto visited = visitor.visit(speeds[i], wind, *history, stop);
        if (!visited)
            throw visited.error();
        const auto spent = total.spent.iterations;
        total = take(history->execution(stop));
        // The per-point limit is reduced by all earlier iterations;
        // the wall clock already shares the same monotonic origin.
        // Restore the cumulative record for subsequent admissions.
        total.limit.iterations += spent;
        total.spent.iterations += spent;
    }
    return total;
} catch (const Failure& error) {
    return std::unexpected(error);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "speed.allocation"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "speed.arithmetic"));
}
} // namespace uvlas::io
