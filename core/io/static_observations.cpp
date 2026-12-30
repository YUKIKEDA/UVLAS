#include "io/static_observations.hpp"

#include "io/external_detail.hpp"

#include <algorithm>
#include <cmath>

namespace uvlas::io {
namespace {
using namespace external_detail;
using structure::PgTriple;
using structure::PgValues;
using Q = Rational;
using Kind = StaticQuantity;
using Value = ObservedComponent;
template <class T>
T take(numeric::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
void current(bool ok) {
    if (!ok)
        throw Code::StaleGeneration;
}
Q unpack(numeric::WordPair x) {
    if (!std::isfinite(x.hi) || !std::isfinite(x.lo))
        throw Code::Nonfinite;
    return Q(x.hi) + Q(x.lo);
}
Value decode(const aero::detail::P1Enclosure& x) {
    if (!std::isfinite(x.radius))
        throw Code::Nonfinite;
    check(x.radius >= 0);
    admit(x.exponent >= -32768 && x.exponent <= 32768);
    const boost::multiprecision::cpp_int p = boost::multiprecision::cpp_int(1)
                                             << static_cast<unsigned>(std::abs(x.exponent));
    const Q scale = x.exponent < 0 ? Q(1, p) : Q(p);
    return {scale * unpack(x.center), scale * Q(x.radius)};
}
void add(Value& value, const Q& weight, const Value& term) {
    value.center += weight * term.center;
    value.radius += abs(weight) * term.radius;
}
class Observe {
    const PreparedStaticPlate& plate_;
    const PlateFields& d_;
    StaticSolutionView state_;
    ObservationLimits cap_;
    const std::stop_token& stop_;
    void step() {
        if (stop_.stop_requested())
            throw Code::Cancelled;
        admit(cap_.actions > 0);
        --cap_.actions;
    }
    template <class T>
    void storage(Size n) {
        admit(n <= cap_.bytes / sizeof(T));
        cap_.bytes -= n * sizeof(T);
    }
    void bound(const Q& x) {
        step();
        admit(boost::multiprecision::msb(denominator(x)) < cap_.exact.bits &&
              (x == 0 || boost::multiprecision::msb(abs(numerator(x))) < cap_.exact.bits));
    }
    Q exact(NodeView node) {
        auto& list = d_.quantities;
        auto it =
            std::lower_bound(list.begin(), list.end(), node.ordinal(), [&](auto& v, auto key) {
                step();
                return v.field < key;
            });
        check(it != list.end() && it->field == node.ordinal());
        return take(it->original.materialize(cap_.exact));
    }
    PgTriple triple(NodeView list) {
        return {exact(at(list, 0)), exact(at(list, 1)), exact(at(list, 2))};
    }
    void verify(const coupled::j1::Conditions& expected) {
        current(expected.key == state_.key && state_.key.patch == d_.shell);
        auto trial = plate_.trial();
        const auto& chart = trial.chart;
        auto position = take(chart.position(state_.free, cap_.chart, stop_));
        current(position.size() == state_.position.size());
        check(position.size() == state_.residual.size() &&
              position.size() == state_.applied_width.size());
        for (Size i = 0; i < position.size(); ++i) {
            step();
            current(position[i] == state_.position[i]);
            for (Size k = 0; k < 3; ++k) {
                bound(state_.residual[i][k]);
                bound(state_.applied_width[i][k]);
                check(state_.applied_width[i][k] >= 0);
            }
        }
        auto& wing = state_.wing;
        current(wing.mapping && wing.geometry &&
                wing.rows.size() == static_cast<U>(d_.chordwise) * d_.spanwise);
        auto points = wing.mapping->topology().input().points;
        current(!points.empty() && points.front().map.value == d_.shell &&
                points.front().map_version == expected.key.generation);
        const auto flow =
            take(plate_.input().conditions(expected.key, expected.step, expected.intervals));
        // Check every prescribed row against
        // the declared step and transport, independent of trial deformation.
        const U n = static_cast<U>(d_.spanwise) + 1;
        const U m = static_cast<U>(d_.chordwise) + 1 + flow.intervals;
        current(points.size() / n == m && points.size() % n == 0);
        bound(expected.step);
        for (U age = 1; age <= flow.intervals; ++age)
            for (U j = 0; j < n; ++j) {
                step();
                const auto& tail = points[(d_.chordwise + age) * n + j];
                current(tail.map.value == d_.shell && tail.map_version == expected.key.generation);
                auto x = d_.frame.origin;
                x[0] += d_.frame.length * (d_.graph.x0 + d_.graph.width * Q(j, n - 1));
                for (Size k = 0; k < 3; ++k) {
                    x[k] += flow.transport[k] * flow.step * age;
                    const double hi = x[k].convert_to<double>();
                    current(std::isfinite(hi) && tail.reference[k].hi == hi);
                    const Q remainder = x[k] - Q(hi);
                    current(tail.reference[k].lo == remainder.convert_to<double>());
                }
            }
        current(flow.chordwise == expected.chordwise && flow.spanwise == expected.spanwise &&
                flow.transport == expected.transport && flow.density == expected.density &&
                unpack(flow.core_radius) == unpack(expected.core_radius));
        for (Size k = 0; k < 3; ++k)
            current(unpack(flow.wind[k]) == unpack(expected.wind[k]) &&
                    unpack(flow.origin[k]) == unpack(expected.origin[k]));
        current(wing.density == flow.density && unpack(wing.radius) == unpack(flow.core_radius));
        for (Size k = 0; k < 3; ++k)
            current(unpack(wing.wind[k]) == unpack(flow.wind[k]) &&
                    unpack(wing.origin[k]) == unpack(flow.origin[k]));
    }
    structure::PgSample locate(const PgTriple& p) {
        auto& patch = plate_.trial().patch.partition;
        for (auto& triangle : patch.data().volumes) {
            step();
            const auto& [a, b, c] = triangle.vertices;
            Q jac = (b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s);
            if (jac <= 0)
                throw Code::GeometryInvalid;
            Q u = ((p[0] - a.s) * (c.t - a.t) - (p[1] - a.t) * (c.s - a.s)) / jac;
            Q v = ((b.s - a.s) * (p[1] - a.t) - (b.t - a.t) * (p[0] - a.s)) / jac;
            if (u >= 0 && v >= 0 && u + v <= 1)
                return {triangle, {u, v, (p[2] + 1) / 2}};
        }
        throw Code::GeometryInvalid;
    }
    void point(NodeView row, StaticObservation& packet) {
        auto p = field(row, "point"), target = field(p, "target");
        check(tag(target) == "shell" && identifier(target, "id") == d_.shell);
        packet.owner = d_.shell;
        auto type = tag(row, "quantity");
        supported(type == "position" || type == "displacement");
        packet.quantity = type == "position" ? Kind::Position : Kind::Displacement;
        packet.location = triple(field(p, "coordinates"));
        auto z = packet.location[2];
        auto side = tag(p, "side");
        packet.depth_side = side == "interior" ? DepthSide::Interior
                            : side == "upper"  ? DepthSide::Upper
                                               : DepthSide::Lower;
        check(side == "interior" ? abs(z) < 1 : side == "upper" ? z == 1 : z == -1);
        auto trial = plate_.trial();
        const std::array samples{locate(packet.location)};
        auto rows = take(structure::pg_samples(trial.patch.transform, d_.frame, samples,
                                               cap_.samples, cap_.bytes, stop_));
        supported(rows.geometry.front().g == 1);
        check(rows.columns == state_.position.size());
        for (Size i = 0; i < rows.columns; ++i) {
            step();
            auto& value = rows.shapes[i].value;
            Q w = value.a + value.b;
            for (Size k = 0; k < 3; ++k) {
                Q x = state_.position[i][k];
                if (type == "displacement")
                    x -= plate_.reference()[i][k];
                packet.components[k].center += w * x;
                bound(packet.components[k].center);
            }
        }
    }
    void reaction(NodeView row, StaticObservation& packet) {
        check(identifier(row, "support") == d_.support);
        packet.owner = d_.support;
        packet.quantity = Kind::Reaction;
        const auto trial = plate_.trial();
        const auto& chart = trial.chart;
        const auto& free = chart.data().free_columns;
        storage<PgTriple>(free.size());
        PgValues r(free.size());
        // For each rigid virtual displacement v, (v - P S v)^T residual
        // equals v^T C^T lambda: P lifts the free entries extracted by S.
        // Form this weight first so the input radii are propagated once.
        for (Size component = 0; component < 6; ++component) {
            auto motion = [&](Size i) {
                PgTriple v{};
                auto axis = component % 3, a = (axis + 1) % 3, b = (axis + 2) % 3;
                const auto& x = state_.position[i];
                auto& origin = packet.location;
                const auto& t = plate_.translation()[i];
                if (component < 3)
                    v[axis] = t;
                else {
                    v[b] = x[a] - origin[a] * t;
                    v[a] = origin[b] * t - x[b];
                }
                return v;
            };
            for (Size j = 0; j < free.size(); ++j) {
                step();
                r[j] = motion(free[j]);
            }
            const auto lift = take(chart.tangent({chart.data().id, r}, cap_.chart, stop_));
            auto& out = packet.components[component];
            for (Size i = 0; i < lift.size(); ++i) {
                step();
                const auto v = motion(i);
                for (Size k = 0; k < 3; ++k) {
                    add(out, v[k] - lift[i][k],
                        {state_.residual[i][k], state_.applied_width[i][k]});
                    bound(out.center);
                    bound(out.radius);
                }
            }
        }
    }
    void air(NodeView row, StaticObservation& packet) {
        auto surfaces = field(row, "surfaces");
        check(surfaces.size() == 1 && read_id(*surfaces.first()) == d_.surface);
        packet.owner = d_.surface;
        auto kind = tag(row, "quantity");
        packet.quantity = kind == "moment"  ? Kind::Moment
                          : kind == "force" ? Kind::Force
                                            : Kind::ForceCoefficient;
        auto& wing = state_.wing;
        const Q scale =
            d_.reference_density * d_.reference_speed * d_.reference_speed * d_.area / 2;
        if (packet.quantity == Kind::ForceCoefficient && scale == 0) {
            packet.status = ValueStatus::ZeroDynamicPressure;
            packet.components.clear();
            return;
        }
        for (Size i = 0; i < 3; ++i) {
            auto& out = packet.components[i];
            if (packet.quantity == Kind::Moment) {
                const auto a = (i + 1) % 3, b = (i + 2) % 3;
                out = decode(wing.moment[i]);
                add(out, unpack(wing.origin[a]) - packet.location[a], decode(wing.force[b]));
                add(out, packet.location[b] - unpack(wing.origin[b]), decode(wing.force[a]));
            } else {
                out = decode(wing.force[i]);
                if (packet.quantity == Kind::ForceCoefficient) {
                    out.center /= scale;
                    out.radius /= scale;
                }
            }
            bound(out.center);
            bound(out.radius);
        }
    }
    StaticObservation evaluate(NodeView row) {
        StaticObservation packet{};
        packet.id = identifier(row, "id");
        supported(tag(field(row, "basis")) == "world");
        auto comparison = field(row, "comparison");
        supported(tag(comparison, "statistic") == "instantaneous");
        auto window = field(comparison, "window");
        packet.time = exact(at(window, 0));
        check(packet.time == exact(at(window, 1)));
        auto side = tag(comparison, "side");
        packet.side = side == "left"    ? ObservationSide::Left
                      : side == "right" ? ObservationSide::Right
                                        : ObservationSide::Both;
        const auto type = tag(row);
        Size n = type == "reaction" ? 6 : 3;
        storage<Value>(n);
        packet.components.resize(n);
        if (type == "point")
            point(row, packet);
        else {
            supported(type == "reaction" || type == "aero");
            packet.location = triple(field(row, "origin"));
            if (type == "reaction")
                reaction(row, packet);
            else
                air(row, packet);
        }
        return packet;
    }

public:
    Observe(const PreparedStaticPlate& plate, StaticSolutionView state, ObservationLimits cap,
            const std::stop_token& stop)
        : plate_(plate), d_(plate.input().data()), state_(state), cap_(cap), stop_(stop) {}
    StaticObservations run(const FieldCatalog& catalog, const coupled::j1::Conditions& expected) {
        step();
        auto source = catalog.identity();
        current(source && source->source.value == d_.source.source.value &&
                source->digest == d_.source.digest && source->bytes == d_.source.bytes &&
                source->envelope == d_.source.envelope);
        verify(expected);
        auto root = schema_detail::ExternalAccess::root(catalog);
        auto list = field(root, "observations");
        auto requests = field(field(field(root, "output"), "observations"), "observations");
        StaticObservations result{d_.source, d_.requirements, expected.key, {}};
        admit(requests.size() <= cap_.rows);
        storage<StaticObservation>(requests.size());
        result.rows.reserve(requests.size());
        for (auto req = requests.first(); req; req = req->next()) {
            auto id = read_id(*req);
            check(id.has_value());
            for (auto& previous : result.rows) {
                step();
                check(previous.id != *id);
            }
            auto row = list.first();
            for (; row; row = row->next()) {
                step();
                if (identifier(*row, "id") == *id)
                    break;
            }
            check(row.has_value());
            result.rows.push_back(evaluate(*row));
            check(result.rows.back().time == result.rows.front().time);
        }
        step();
        return result;
    }
};
} // namespace
numeric::Result<StaticObservations>
observe_static_plate(const FieldCatalog& catalog, const PreparedStaticPlate& plate,
                     const coupled::j1::Conditions& expected, StaticSolutionView state,
                     const ObservationLimits& cap, const std::stop_token& stop) noexcept try {
    return Observe(plate, state, cap, stop).run(catalog, expected);
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure{code, "plate.observe"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "plate.observe"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "plate.observe"});
}
} // namespace uvlas::io
