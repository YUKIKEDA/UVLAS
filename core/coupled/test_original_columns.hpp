#pragma once
#include "coupled/endpoint_radii.hpp"
#include "coupled/force_assembly.hpp"
#include "coupled/history_vector.hpp"
#include "coupled/pg_grid.hpp"

#include <catch2/catch_test_macros.hpp>

#include <iostream>

namespace uvlas::coupled::j1::column_test {
using namespace structure;
using Q = Rational;
using W = numeric::WordPair;
using aero::Position;
namespace flow = aero::detail;
template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        FAIL(value.error().operation.data()
             << " code " << static_cast<unsigned>(value.error().code));
    return std::move(*value);
}
// Reconstruct signed differences at the four vertices and one station
// independently from the packed value and direction. The linear map is
// fixed. Its velocity must be replayed with the actual packed coefficients.
struct SampleGaps {
    PgTriple location{}, speed{}, chord{}, span{};
};
inline std::vector<SampleGaps> sample_gaps(const j1::grid::Mesh& mesh, const j1::MovingWing& motion,
                                           const PgValues& q, const PgValues& v, bool delta) {
    const auto jac = motion.value.kinematics->motion();
    const auto points = motion.value.contact->topology().input().points;
    const auto& widths = delta ? motion.direction_error : motion.value.error;
    const auto& stations = delta ? motion.stations : motion.value.stations;
    std::vector<SampleGaps> result;
    auto scalar = [](W a) -> Q { return Q(a.hi) + Q(a.lo); };
    auto real = [](const PgRadical& a) -> Q { return a.a + a.b; };
    REQUIRE(points.size() == 2 * (stations.size() + 1));
    REQUIRE((stations.size() == 1 || stations.size() == 2));
    REQUIRE(mesh.sites.size() == points.size() + stations.size());
    for (std::size_t i = 0; i < mesh.sites.size(); ++i) {
        const auto& site = mesh.sites[i];
        const auto& geo = mesh.rows.geometry.at(i);
        const bool vertex = site.kind == uvlas::coupled::transfer::Kind::Vertex;
        REQUIRE(geo.g == 1);
        SampleGaps gap;
        for (std::size_t j = 0; j < q.size(); ++j) {
            const auto& s = mesh.rows.shapes.at(i * q.size() + j);
            const Q w = real(s.value);
            Q dc{}, ds{};
            if (!vertex) {
                for (unsigned k = 0; k < 3; ++k) {
                    dc -= real(s.gradient[k]) * real(geo.jacobian[k][1]);
                    ds += real(s.gradient[k]) * real(geo.jacobian[k][0]);
                }
            }
            for (unsigned k = 0; k < 3; ++k) {
                gap.location[k] += w * q[j][k];
                gap.speed[k] += w * v[j][k];
                gap.chord[k] += dc * q[j][k];
                gap.span[k] += ds * q[j][k];
            }
        }
        const auto n = static_cast<std::size_t>(site.id);
        if (vertex) {
            REQUIRE(n < points.size());
            REQUIRE(points[n].id.value == site.id);
            REQUIRE(motion.bound.at(n).point == points[n].id);
        } else {
            REQUIRE(n < stations.size());
            REQUIRE(stations[n].face.value == site.id);
        }
        for (unsigned k = 0; k < 3; ++k) {
            if (vertex) {
                gap.location[k] -=
                    scalar(delta ? motion.bound.at(n).location[k] : points[n].current[k]);
                const auto row = 3 * n + k;
                for (auto j = jac.offsets[row]; j < jac.offsets[row + 1]; ++j) {
                    const auto& term = jac.jacobian[static_cast<std::size_t>(j)];
                    const auto column = term.column.value;
                    const auto velocity =
                        delta ? motion.dofs.at(column).velocity : jac.dofs[column].velocity;
                    gap.speed[k] -= scalar(term.coefficient) * scalar(velocity);
                }
            } else {
                const auto& st = stations[n];
                gap.location[k] -= scalar(st.location[k]);
                gap.speed[k] -= scalar(st.surface_velocity[k]);
                gap.chord[k] -= scalar(st.chord_tangent[k]);
                gap.span[k] -= scalar(st.span_tangent[k]);
            }
            REQUIRE(abs(gap.location[k]) <= widths.metres);
            REQUIRE(abs(gap.speed[k]) <= widths.speed);
            REQUIRE(abs(gap.chord[k]) <= widths.tangent);
            REQUIRE(abs(gap.span[k]) <= widths.tangent);
        }
        result.push_back(std::move(gap));
    }
    return result;
}
// Assemble uncondensed columns with the same two-word aerodynamic inputs
// used by the production tangent. Local widths below are conditional on
// those inputs. They do not certify the preceding map or a solved history.
struct OriginalColumn {
    std::vector<std::pair<Q, Q>> rows;
    uvlas::coupled::transfer::Widths base, direction;
    std::uint64_t steps;
    std::vector<SampleGaps> base_sites{}, direction_sites{};
};
OriginalColumn original_column(const auto& t, const j1::TransientInput& x,
                               const j1::TransientLimits& e, shell::Bdf2Point& point,
                               unsigned column, double low = 0) {
    const auto panels = x.parent->wake()->circulation().size();
    const auto first = 216 + panels;
    REQUIRE(t.u.size() == 72);
    REQUIRE(column < first + 3 * x.positions.size());
    const auto& model = t.model;
    const auto& trial = model.plate.trial;
    const auto& chart = trial.chart;
    auto grid = model.grid;
    grid.key = x.key;
    auto dr = t.u, du = t.u;
    if (column < 216) {
        dr.at(column / 3)[column % 3] = 1;
        du.at(column / 3)[column % 3] = 3 / (2 * model.plate.step);
    }
    const auto q = take(chart.position(x.structure.position, e.plate.chart));
    const auto v = take(chart.tangent(x.structure.velocity, e.plate.chart));
    const auto dq = take(chart.tangent({t.id, dr}, e.plate.chart));
    const auto dv = take(chart.tangent({t.id, du}, e.plate.chart));
    const auto measured = take(j1::mapping::measured_wing(trial.patch, grid, {x.key, q, v, {1}},
                                                          {x.key, dq, dv, {1}}, e.mapping));
    const auto& motion = measured.motion;
    const auto& m = motion.value;
    const auto& parent = *x.parent;
    std::vector<flow::MaterialPosition> d;
    for (const auto& p : x.positions)
        d.push_back({p.id, {}});
    if (column >= first)
        d.at((column - first) / 3).position[(column - first) % 3].hi = 1;
    std::vector<flow::CirculationVariation> given;
    for (const auto& g : parent.wake()->circulation()) {
        const W delta = column == 216 + given.size() ? W{1, low} : W{};
        given.push_back({g.face, delta});
    }
    const flow::UnsteadyDirection direction{parent.wake(),
                                            m.kinematics,
                                            flow::FixedHistory{},
                                            motion.bound,
                                            motion.dofs,
                                            {},
                                            motion.stations,
                                            d,
                                            {},
                                            {},
                                            {},
                                            {},
                                            {},
                                            std::span<const flow::CirculationVariation>{given}};
    const auto air = take(flow::linearize_unsteady({parent.wake(),
                                                    m.contact,
                                                    m.kinematics,
                                                    m.stations,
                                                    x.positions,
                                                    {},
                                                    {3},
                                                    model.growth.id,
                                                    model.growth.input_revision,
                                                    x.wind,
                                                    x.origin,
                                                    model.air_density,
                                                    flow::FixedAge{2}},
                                                   direction, e.flow, e.tangent_residual_scale));
    std::vector<Position> material_delta;
    for (const auto& p : d)
        material_delta.push_back(p.position);
    const auto extra = take(j1::mapping::endpoint_radii(model, x, e, measured, air, material_delta,
                                                        nullptr, {2, 131072, 1000000}));
    REQUIRE(extra.transport.size() == material_delta.size());
    REQUIRE(extra.vertex_force.size() == measured.points.size());
    REQUIRE(extra.normal_speed.size() == panels);
    if (column >= 216)
        for (const auto& radius : extra.normal_speed)
            REQUIRE(radius > 0);
    const auto loads = take(j1::plate_forces(motion, air, e.mapping.actions));
    const std::stop_token stop;
    chart_detail::Work work{e.plate.integration, stop};
    const auto f = j1::force_detail::assemble(chart, x.structure.load, loads.value, e.value, work,
                                              0, &e.plate.chart);
    const auto df = j1::force_detail::assemble(chart, {t.id, t.zero}, loads.derivative,
                                               e.derivative, work, 0, &e.plate.chart);
    const auto state = take(shell::plate_bdf2(
        model.plate, x.time, {x.structure.position, x.structure.velocity, {t.id, f.total}},
        {{t.id, dr}, {t.id, du}, {t.id, df.total}}, {parent.current(), parent.earlier()}, {},
        e.plate, stop, e.projection, &point));
    const auto radius =
        j1::force_detail::assemble(chart, {t.id, t.zero}, loads.derivative, e.derivative, work,
                                   state.derivative_width, &e.plate.chart);
    REQUIRE(state.derivative.kinematic == t.u);
    OriginalColumn result{{}, m.error, motion.direction_error, air.value.usage.steps};
    const auto& force = state.derivative.balance.dual.free_force;
    for (std::size_t i = 0; i < force.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            result.rows.emplace_back(force[i][k], radius.width.at(i)[k]);
    REQUIRE(air.rows.size() == panels);
    for (std::size_t i = 0; i < panels; ++i) {
        REQUIRE(air.rows[i].equation.face == given[i].face);
        result.rows.push_back(j1::grid::read(air.rows[i].equation.residual));
    }
    for (const auto& r : air.transport)
        for (const auto& eq : r.residual)
            result.rows.push_back(j1::grid::read(eq));
    REQUIRE(result.rows.size() == first + 3 * x.positions.size());
    REQUIRE(result.steps > 0);
    REQUIRE(result.base.metres > 0);
    REQUIRE(result.base.tangent > 0);
    REQUIRE(result.base.coefficient > 0);
    j1::grid::Work mesh_work{e.mapping.actions, stop};
    const auto mesh = j1::grid::build(trial.patch, grid, 0, e.mapping, mesh_work);
    result.base_sites = sample_gaps(mesh, motion, q, v, false);
    result.direction_sites = sample_gaps(mesh, motion, dq, dv, true);
    if (column == 2 && panels == 1) {
        REQUIRE(result.direction.metres > 0);
        REQUIRE(result.direction.speed > 0);
        REQUIRE(result.direction.tangent > 0);
        const auto& station = m.stations.front();
        auto scalar = [](W word) -> Q { return Q(word.hi) + Q(word.lo); };
        const Q gap = abs(result.direction_sites.at(4).speed[2]);
        REQUIRE(gap <= result.direction.speed);
        PgTriple area{};
        for (unsigned k = 0; k < 3; ++k) {
            const auto i = (k + 1) % 3, j = (k + 2) % 3;
            area[k] = scalar(station.chord_tangent[i]) * scalar(station.span_tangent[j]) -
                      scalar(station.chord_tangent[j]) * scalar(station.span_tangent[i]);
        }
        const Q norm2 = area[0] * area[0] + area[1] * area[1] + area[2] * area[2];
        REQUIRE(norm2 > 0);
        const Q projected2 = gap * gap * area[2] * area[2];
        const Q conditional = result.rows[216].second;
        // A nonzero contribution below the local width still needs to
        // be added. The aggregate speed bound, if assigned to this
        // component, admits a change beyond the entire local interval.
        REQUIRE(projected2 > 0);
        REQUIRE(projected2 < conditional * conditional * norm2);
        const auto& speed_bound = result.direction.speed;
        REQUIRE(speed_bound * speed_bound * area[2] * area[2] >
                4 * conditional * conditional * norm2);
    }
    return result;
}
// Same equilibrium and history as the residual. Export only the values
// required to bound PG input conversion, keeping both words exactly.
void export_mapping(const auto& t, const j1::TransientInput& x, const j1::TransientLimits& e,
                    const j1::HistoryProduct& product) {
    auto exact = [](W z) -> Q { return Q(z.hi) + Q(z.lo); };
    const auto& trial = t.model.plate.trial;
    const auto& chart = trial.chart;
    auto grid = t.model.grid;
    grid.key = x.key;
    const std::stop_token stop;
    j1::grid::Work work{e.mapping.actions, stop};
    const auto mesh = j1::grid::build(trial.patch, grid, 0, e.mapping, work);
    const auto& step = product.step;
    const auto& flow_state = step.action.flow.value;
    const auto& wake = *flow_state.candidate;
    const auto& top = wake.geometry()->topology();
    const auto& next = step.next;
    REQUIRE(next.current.position.size() == 72);
    const auto panels = flow_state.rows.size(), vertices = 2 * (panels + 1);
    REQUIRE((panels == 1 || panels == 2));
    REQUIRE(t.model.grid.chordwise == 1);
    REQUIRE(t.model.grid.spanwise == panels);
    REQUIRE(next.material.size() == vertices);
    REQUIRE(step.parent_mapping_error.metres == 0);
    REQUIRE(wake.circulation().size() == panels);
    Q peak{};
    if (panels == 2) {
        std::cout << "map physics " << exact(wake.model().radius) << " " << exact(wake.model().step)
                  << " " << Q(t.model.air_density) << "\n";
    } else {
        REQUIRE(exact(wake.model().radius) == Q(3, 4));
        REQUIRE(exact(wake.model().step) == Q(1, 2));
        REQUIRE(t.model.air_density == 1.25);
    }
    for (std::size_t i = 0; i < panels; ++i) {
        const auto gamma = exact(wake.circulation()[i].gamma);
        REQUIRE(gamma == exact(x.parent->wake()->circulation()[i].gamma));
        REQUIRE(gamma == exact(x.parent->wake()->prior_circulation()[i].gamma));
        peak = std::max(peak, Q(abs(gamma)));
        std::cout << "map gamma " << gamma << " " << exact(next.circulation.at(i).delta) << " "
                  << product.conversion << "\n";
    }
    for (const auto& strength : wake.strengths()) {
        REQUIRE(abs(exact(strength.value.real)) <= peak);
        REQUIRE(exact(strength.value.imag) == 0);
    }
    auto vector = [&](const Position& v) {
        for (auto z : v)
            std::cout << " " << exact(z);
    };
    std::cout << "map wind";
    vector(x.wind);
    std::cout << "\n";
    for (const auto& face : flow_state.rows) {
        const auto& station = face.equation.station;
        std::cout << "map station";
        vector(station.location);
        vector(station.chord_tangent);
        vector(station.span_tangent);
        vector(station.surface_velocity);
        std::cout << "\n";
    }
    for (const auto& p : top.input().points) {
        std::cout << "map point " << p.id.value;
        vector(p.current);
        std::cout << "\n";
    }
    for (const auto& f : top.facets()) {
        std::cout << "map triangle "
                  << (std::holds_alternative<uvlas::aero::Bound>(f.role) ? 1 : 0);
        for (auto id : f.vertices)
            std::cout << " " << id.value;
        std::cout << "\n";
    }
    for (const auto& edge : flow_state.edges)
        std::cout << "map edge " << edge.load.first.value << " " << edge.load.last.value << "\n";
    for (std::size_t j = 0; j < vertices; ++j) {
        const auto& row = wake.rows()[j];
        REQUIRE(row.stencil == (j < panels + 1 ? flow::Stencil::Bdf2 : flow::Stencil::Birth));
        std::cout << "map material " << row.vertex.value;
        vector(next.material[j].position);
        std::cout << "\n";
    }
    const auto& state = next.current;
    const auto dq = take(chart.tangent({t.id, state.position}, e.plate.chart));
    const auto q = take(chart.position(x.structure.position, e.plate.chart));
    const auto v = take(chart.tangent(x.structure.velocity, e.plate.chart));
    REQUIRE(v == t.zero);
    const auto measured = take(j1::mapping::measured_wing(
        trial.patch, grid, {x.key, q, v, {1}}, {x.key, dq, state.velocity, {1}}, e.mapping));
    const auto& motion = measured.motion;
    // This probe perturbs only the earlier position of the first
    // survivor. The parent velocity derivative must vanish exactly.
    j1::StepVariation input{};
    input.owner = x.parent;
    input.current = {t.id, x.parent->current().time, t.u, t.zero, x.parent->current().origin};
    REQUIRE(next.earlier.position == input.current.position);
    REQUIRE(next.earlier.velocity == input.current.velocity);
    input.earlier = {t.id, x.parent->earlier().time, t.u, t.zero, x.parent->earlier().origin};
    const auto& parent = *x.parent->wake();
    for (const auto& g : parent.circulation())
        input.circulation.push_back({g.face, {}});
    for (const auto& g : parent.prior_circulation())
        input.prior.push_back({g.face, {}});
    for (const auto& row : parent.rows())
        input.material.push_back({row.id, {}, {}});
    input.material.at(panels + 1).previous[0].hi = 0x1p-9;
    for (const auto& b : parent.bands())
        if (b.epoch != parent.material_epoch())
            input.released.push_back({b.trailing, b.epoch, {}});
    std::vector<Position> material;
    for (const auto& row : next.material)
        material.push_back(row.position);
    auto evaluate = [&](const j1::StepVariation* past) {
        return take(j1::mapping::endpoint_radii(t.model, x, e, measured, step.action.flow, material,
                                                past, {2, 131072, 1000000}));
    };
    const auto fixed = evaluate(nullptr), both = evaluate(&input);
    REQUIRE(fixed.vertex_force == both.vertex_force);
    REQUIRE(fixed.normal_speed == both.normal_speed);
    REQUIRE(fixed.transport == both.transport);
    for (const auto& r : both.transport)
        REQUIRE(r > 0);
    const auto base = sample_gaps(mesh, motion, q, v, false);
    const auto delta = sample_gaps(mesh, motion, dq, state.velocity, true);
    auto check = [](const j1::mapping::Field& field, const PgTriple& value,
                    const PgTriple& direction) {
        REQUIRE(field.gap == abs(value[0]) + abs(value[1]) + abs(value[2]));
        REQUIRE(field.direction_gap == abs(direction[0]) + abs(direction[1]) + abs(direction[2]));
    };
    for (std::size_t i = 0; i < delta.size(); ++i) {
        const auto& site = delta[i];
        if (i < vertices) {
            check(measured.points.at(i), base[i].location, site.location);
            check(measured.surface_velocity.at(i), base[i].speed, site.speed);
        } else {
            const auto& s = measured.stations.at(i - vertices);
            check(s.position, base[i].location, site.location);
            check(s.velocity, base[i].speed, site.speed);
            check(s.chord, base[i].chord, site.chord);
            check(s.span, base[i].span, site.span);
        }
        std::cout << "map gap";
        for (const auto& field : {site.location, site.speed, site.chord, site.span})
            for (const auto& z : field)
                std::cout << " " << z;
        std::cout << "\n";
    }
    for (std::size_t k = 0; k < t.u.size(); ++k) {
        for (unsigned axis = 0; axis < 3; ++axis)
            REQUIRE(state.velocity.at(chart.data().free_columns.at(k))[axis] ==
                    3 * state.position[k][axis] / (2 * t.model.plate.step));
        std::cout << "map free";
        for (const auto& z : state.position[k])
            std::cout << " " << z;
        std::cout << "\n";
        auto basis = t.u;
        basis[k] = {1, 1, 1};
        const auto col = take(chart.tangent({t.id, basis}, e.plate.chart));
        std::cout << "map shape";
        for (std::size_t i = 0; i < mesh.sites.size(); ++i) {
            const auto& geo = mesh.rows.geometry.at(i);
            const auto real = [](const PgRadical& a) -> Q { return a.a + a.b; };
            Q location{}, dc{}, ds{};
            for (std::size_t j = 0; j < col.size(); ++j) {
                REQUIRE(col[j][0] == col[j][1]);
                REQUIRE(col[j][0] == col[j][2]);
                const auto& shape = mesh.rows.shapes.at(i * col.size() + j);
                location += real(shape.value) * col[j][0];
                if (i >= vertices)
                    for (unsigned a = 0; a < 3; ++a) {
                        dc -= real(shape.gradient[a]) * real(geo.jacobian[a][1]) * col[j][0];
                        ds += real(shape.gradient[a]) * real(geo.jacobian[a][0]) * col[j][0];
                    }
            }
            std::cout << " " << location;
            if (i >= vertices)
                std::cout << " " << dc << " " << ds;
        }
        std::cout << "\n";
    }
}
void write_column(const auto& t, const j1::TransientInput& x, const j1::TransientLimits& e,
                  shell::Bdf2Point& point, unsigned j) {
    const auto col = original_column(t, x, e, point, j);

    std::cout << "column " << j << " " << col.steps << "\n";
    for (const auto& [c, w] : col.rows) {
        REQUIRE(w >= 0);
        std::cout << "entry " << j << " " << c << " " << w << "\n";
    }
    for (const auto* sites : {&col.base_sites, &col.direction_sites}) {
        for (const auto& site : *sites) {
            std::cout << "site " << j;
            for (const auto& field : {site.location, site.speed, site.chord, site.span})
                for (const auto& value : field)
                    std::cout << " " << value;
            std::cout << "\n";
        }
    }
    std::cout.flush();
    REQUIRE(std::cout.good());
}
} // namespace uvlas::coupled::j1::column_test
