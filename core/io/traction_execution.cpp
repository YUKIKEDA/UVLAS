#include "io/traction_execution.hpp"

#include "io/external_detail.hpp"
#include "numeric/owned_array.hpp"
#include "structure/pg_chart_detail.hpp"

#include <algorithm>

namespace uvlas::io {
namespace {
using namespace external_detail;
namespace shell = structure::shell;
using structure::PgTriple;
using Q = Rational;
using numeric::Failure;
template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
struct Settings {
    const PlateFields& plate;
    ObservationLimits limits;
    const std::stop_token& stop;
    void tick() {
        if (stop.stop_requested())
            throw Code::Cancelled;
        admit(limits.actions > 0);
        --limits.actions;
    }
    Q exact(NodeView v) {
        auto it = std::lower_bound(plate.quantities.begin(), plate.quantities.end(), v.ordinal(),
                                   [&](const auto& x, auto id) {
                                       tick();
                                       return x.field < id;
                                   });
        if (it == plate.quantities.end() || it->field != v.ordinal())
            throw Code::StaleGeneration;
        return take(it->original.materialize(limits.exact));
    }
    PgTriple triple(NodeView list) {
        check(list.size() == 3);
        return {exact(at(list, 0)), exact(at(list, 1)), exact(at(list, 2))};
    }
    shell::PlateLinear linear(NodeView root) {
        auto n = field(root, "numerics");
        auto solver = field(n, "linear"), accuracy = field(solver, "accuracy"),
             memory = field(solver, "backend_memory");
        supported(tag(solver, "backend") == "sparse_llt" && tag(accuracy, "norm") == "infinity" &&
                  tag(memory, "admission") == "estimate" && tag(field(n, "eigen")) == "none" &&
                  tag(field(n, "wake_rows")) == "none" &&
                  tag(field(field(n, "quadrature"), "aero")) == "none");
        const auto bytes =
            std::min(integer(field(memory, "maximum_bytes")),
                     integer(field(field(root, "resources"), "maximum_memory_bytes")));
        check(bytes >= 0);
        return {exact(field(accuracy, "absolute")), exact(field(accuracy, "relative")),
                exact(field(accuracy, "backward")), static_cast<U>(bytes)};
    }
    Q tolerance(NodeView row, Size k) {
        auto budget = field(row, "budget");
        const Q scale = exact(at(field(budget, "scale"), k));
        check(scale > 0);
        auto bound = [&](NodeView group) -> Q {
            const auto a = exact(at(field(group, "absolute"), k)),
                       b = exact(at(field(group, "relative"), k));
            check(a >= 0 && b >= 0);
            return a + scale * b;
        };
        const Q total = bound(budget) / 20;
        for (auto group = field(budget, "groups").first(); group; group = group->next()) {
            tick();
            if (tag(*group) == "algebra") {
                supported(tag(*group, "status") == "required");
                return std::min(total, bound(*group));
            }
        }
        throw Code::Unsupported;
    }
};
struct Observe {
    const TractionPlate& plate;
    StaticObservations plan;
    std::array<Q, 9> tolerance{};
    numeric::Array<Q> weights;
    PgTriple world(const PgTriple& x) const {
        PgTriple y{};
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j)
                y[i] += plate.world.rotation[i][j] * x[j];
        return y;
    }
    void prepare(Settings& s, NodeView root) {
        auto rows = field(root, "observations");
        supported(rows.size() == 2);
        admit(rows.size() <= s.limits.rows);
        plan.rows.resize(2);
        for (auto row = rows.first(); row; row = row->next()) {
            const bool point = tag(*row) == "point";
            supported((point || tag(*row) == "reaction") && tag(field(*row, "basis")) == "world");
            auto& packet = plan.rows[point ? 0 : 1];
            check(packet.components.empty());
            packet.id = identifier(*row, "id");
            auto comparison = field(*row, "comparison"), window = field(comparison, "window");
            supported(tag(comparison, "statistic") == "instantaneous" &&
                      tag(comparison, "side") == "right" &&
                      tag(field(comparison, "reference")) == "file");
            packet.time = s.exact(at(window, 0));
            check(packet.time == s.exact(at(window, 1)));
            packet.side = ObservationSide::Right;
            packet.components.resize(point ? 3 : 6);
            for (Size k = 0; k < packet.components.size(); ++k)
                tolerance[(point ? 0 : 3) + k] = s.tolerance(*row, k);
            if (point) {
                auto p = field(*row, "point"), target = field(p, "target");
                supported(tag(*row, "quantity") == "displacement" && tag(target) == "shell" &&
                          tag(p, "side") == "interior");
                packet.quantity = StaticQuantity::Displacement;
                packet.depth_side = DepthSide::Interior;
                packet.owner = identifier(target, "id");
                packet.location = s.triple(field(p, "coordinates"));
                check(packet.owner == s.plate.shell && abs(packet.location[2]) < 1);
                const auto trial = plate.local.trial();
                const auto& location = packet.location;
                for (auto& triangle : trial.patch.partition.data().volumes) {
                    s.tick();
                    const auto& [a, b, c] = triangle.vertices;
                    Q jac = (b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s);
                    if (jac <= 0)
                        throw Code::GeometryInvalid;
                    Q u = ((location[0] - a.s) * (c.t - a.t) - (location[1] - a.t) * (c.s - a.s)) /
                          jac;
                    Q v = ((b.s - a.s) * (location[1] - a.t) - (b.t - a.t) * (location[0] - a.s)) /
                          jac;
                    if (u < 0 || v < 0 || u + v > 1)
                        continue;
                    const std::array samples{
                        structure::PgSample{triangle, {u, v, (location[2] + 1) / 2}}};
                    const auto table =
                        take(structure::pg_samples(trial.patch.transform, s.plate.frame, samples,
                                                   s.limits.samples, s.limits.bytes, s.stop));
                    supported(table.geometry.front().g == 1);
                    admit(table.columns <= s.limits.bytes / sizeof(Q));
                    weights.reserve(table.columns);
                    for (const auto& shape : table.shapes)
                        weights.push_back(shape.value.a + shape.value.b);
                    break;
                }
                if (weights.empty())
                    throw Code::GeometryInvalid;
            } else {
                packet.quantity = StaticQuantity::Reaction;
                packet.location = s.triple(field(*row, "origin"));
                packet.owner = identifier(*row, "support");
                check(packet.owner == s.plate.support);
            }
        }
        check(plan.rows[0].time == plan.rows[1].time && plan.rows[0].id != plan.rows[1].id);
    }
    std::array<Q, 9> values(const shell::PlateAction& state,
                            structure::trace_detail::Work& w) const {
        const auto translation = plate.local.translation();
        check(translation.size() == state.position.size() && weights.size() == translation.size() &&
              state.residual.support.size() == weights.size() &&
              plate.local.reference().size() == weights.size());
        std::array<Q, 9> result{};
        PgTriple local{};
        for (Size i = 0; i < weights.size(); ++i) {
            w.charge(3);
            const auto f = world(state.residual.support[i]);
            auto x = world(state.position[i]);
            for (unsigned k = 0; k < 3; ++k) {
                local[k] += weights[i] * (state.position[i][k] - plate.local.reference()[i][k]);
                x[k] += (plate.world.origin[k] - plan.rows[1].location[k]) * translation[i];
                result[3 + k] += translation[i] * f[k];
            }
            for (unsigned k = 0; k < 3; ++k) {
                const auto a = (k + 1) % 3, b = (k + 2) % 3;
                result[6 + k] += x[a] * f[b] - x[b] * f[a];
            }
        }
        const auto u = world(local);
        std::copy(u.begin(), u.end(), result.begin());
        for (const auto& x : result)
            w.check(x);
        return result;
    }
};
} // namespace
numeric::Result<TractionRun> run_traction_plate(const CheckedCase& source,
                                                const TractionInput& input,
                                                const ObservationLimits& limits,
                                                unsigned factor_bits,
                                                const std::stop_token& stop) noexcept try {
    const auto& policy = input.numerics;
    auto budget = take(numeric::ExecutionBudget::start(input.validated_at, policy.execution));
    (void)take(budget.inspect(stop));
    const auto& plate = input.plate;
    const auto& local = plate.local;
    const auto& d = local.input().data();
    const auto& catalog = source.input().catalog();
    const auto identity = catalog.identity();
    if (!identity || identity->digest != policy.source.digest ||
        identity->source.value != policy.source.source.value ||
        d.source.digest != identity->digest || policy.requirements.digest != d.requirements.digest)
        throw Code::StaleGeneration;
    auto root = ExternalAccess::root(catalog);
    Settings settings{d, limits, stop};
    Observe obs{plate, {d.source, d.requirements, {1, 1, d.shell, 1, 1}, {}}, {}, {}};
    obs.prepare(settings, root);
    auto cap = limits.chart;
    auto linear = settings.linear(root);
    const auto& s = policy.scales;
    supported(!s.aero && policy.absolute > 0 && policy.correction > 0);
    const Q force = *std::ranges::min_element(s.force_balance),
            length = *std::ranges::min_element(s.shell_position);
    const Q force_tol = std::min(policy.absolute, Q(1, 10000000000LL));
    const Q correction_tol = std::min(policy.correction, Q(1, 100000000000LL));
    linear.absolute *= force;
    const shell::PlateNewton options{force,
                                     length,
                                     force_tol,
                                     correction_tol,
                                     force_tol,
                                     policy.minimum_step,
                                     std::min(30U, policy.maximum_iterations),
                                     std::min(12U, policy.maximum_line_searches),
                                     cap};
    const shell::PlateLimits integration{cap, cap, policy.maximum_subdivisions};
    const auto proof = take(shell::PlateIntegration::prepare(
        local.trial(), policy.primary, policy.independent, factor_bits, integration, cap, stop));
    structure::trace_detail::Work work{cap, stop};
    std::optional<std::array<Q, 9>> last;
    const shell::TensionRun run{
        proof, linear, budget,
        [&](const shell::PlateAction& previous,
            const shell::PlateAction& next) -> numeric::Result<bool> {
            if (!last)
                last = obs.values(previous, work);
            auto current = obs.values(next, work);
            bool stable = true;
            for (Size i = 0; i < current.size(); ++i)
                stable = stable && abs(current[i] - (*last)[i]) <= obs.tolerance[i];
            for (const auto i : local.trial().chart.data().free_columns)
                for (unsigned k = 0; k < 3; ++k)
                    stable = stable && abs(next.position[i][k] - previous.position[i][k]) <=
                                           length * correction_tol;
            last = std::move(current);
            return stable;
        }};
    const auto solution =
        shell::solve_plate_tension(local.trial(), plate.traction, options, integration, stop, &run);
    if (!solution)
        throw solution.error().cause;
    const auto accepted = obs.values(solution->action, work);
    if (!last || *last != accepted)
        throw Code::StaleGeneration;
    Size j = 0;
    for (auto& packet : obs.plan.rows)
        for (auto& v : packet.components)
            v.center = accepted[j++];
    StaticObservations output{d.source, d.requirements, obs.plan.key, {}};
    const auto list = field(field(field(root, "output"), "observations"), "observations");
    check(list.size() <= obs.plan.rows.size());
    for (auto item = list.first(); item; item = item->next()) {
        auto id = read_id(*item);
        auto it = std::ranges::find(obs.plan.rows, id, &StaticObservation::id);
        check(it != obs.plan.rows.end() &&
              std::ranges::find(output.rows, id, &StaticObservation::id) == output.rows.end());
        output.rows.push_back(*it);
    }
    return TractionRun{std::move(output), std::move(obs.plan), take(budget.inspect(stop))};
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "traction.solve"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "traction.storage"));
} catch (...) {
    return std::unexpected(
        numeric::Failure(numeric::Code::PrecisionUnresolved, "traction.arithmetic"));
}
} // namespace uvlas::io
