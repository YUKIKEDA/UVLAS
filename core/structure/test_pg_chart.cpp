#include "structure/pg_chart.hpp"
#include "structure/pg_initial_points.hpp"
#include "structure/pg_test_patch.hpp"

#include <tuple>

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::trace_test;
constexpr PgChartLimits limits{budget, 8, 12, 1024, 1024, 100000, true};
using Patches = std::array<PgGlobalPatch, 4>;
using Sources = std::array<PgConstraintSource, 6>;
PgGlobalPatch block(std::uint64_t id, const Patch& p) {
    return {id, p.transform, p.partition, p.frame};
}
PgGlobalConstraints cycle(bool reverse = false) {
    // Two copies of each side have distinct physical IDs. The fourth
    // joint closes the cycle and the fifth repeats its first edge.
    const auto a = patch(false), b = patch(true);
    const auto right = b.side();
    const auto joint = PgTrace::make(a.side(), &right, nullptr, budget);
    const auto support = PgTrace::make(a.side(), nullptr, nullptr, budget);
    REQUIRE(joint);
    REQUIRE(support);
    auto result = [&]() {
        if (reverse)
            return PgGlobalConstraints::prepare(
                Patches{block(1, a), block(9, b), block(77, a), block(42, b)},
                Sources{{{5, *support, 2, {}},
                         {4, *joint, 2, 1},
                         {3, *joint, 0, 1},
                         {2, *joint, 0, 3},
                         {1, *joint, 2, 3},
                         {5, *joint, 2, 3}}},
                limits);
        return PgGlobalConstraints::prepare(
            Patches{block(42, b), block(77, a), block(9, b), block(1, a)},
            Sources{{{5, *joint, 1, 0},
                     {1, *joint, 1, 0},
                     {2, *joint, 3, 0},
                     {3, *joint, 3, 2},
                     {4, *joint, 1, 2},
                     {5, *support, 1, {}}}},
            limits);
    }();
    REQUIRE(result);
    const auto& d = result->data();
    REQUIRE(d.original.size() ==
            5 * joint->data().original.size() + support->data().original.size());
    if (!reverse) {
        const auto q = coordinates(d.columns);
        const auto product = result->apply({d.id, q}, budget);
        REQUIRE(product);
        std::size_t i = 0;
        for (const auto& [left, r] : std::array<std::pair<unsigned, unsigned>, 6>{
                 {{1, 0}, {1, 0}, {3, 0}, {3, 2}, {1, 2}, {1, 1}}}) {
            const auto& trace = left == r ? *support : *joint;
            auto x = trace.data().reference;
            const auto start = q.begin() + d.blocks[left].offset;
            x.values.assign(start, start + d.blocks[left].columns);
            if (left != r) {
                const auto other = q.begin() + d.blocks[r].offset;
                x.values.insert(x.values.end(), other, other + d.blocks[r].columns);
            }
            const auto local = trace.apply(x, budget);
            REQUIRE(local);
            for (std::size_t j = 0; j < local->product.size(); ++j, ++i) {
                REQUIRE(product->at(i) == local->product[j]);
                REQUIRE(d.original[i].ordinal == j);
                REQUIRE(d.original[i].left == d.blocks[left].physical);
                REQUIRE(d.original[i].row.scale == trace.data().original[j].scale);
                REQUIRE(std::ranges::is_sorted(d.entries(i), {}, &PgWeight::column));
            }
        }
    }
    return std::move(*result);
}
PgValues free_part(const PgChartData& d, const PgValues& x) {
    PgValues r;
    r.reserve(d.free_columns.size());
    for (const auto j : d.free_columns)
        r.push_back(x[j]);
    return r;
}
void all_zero(const uvlas::numeric::Result<PgValues>& x) {
    REQUIRE(x);
    for (const auto& v : *x)
        REQUIRE(v == PgTriple{});
}
TEST_CASE("PG chart solves a closed loop with every original row and dual preserved",
          "[pg][N4-04][SH-D05][SH-D06]") {
    auto equations = cycle();
    const auto chart = PgSparseChart::prepare(std::move(equations), limits);
    REQUIRE(chart);
    const auto& d = chart->data();
    const auto& global = chart->equations();
    const auto& g = global.data();
    const auto& info = d.preparation;
    REQUIRE(info.nanoseconds.has_value());
    REQUIRE(info.rank == d.pivots.size());
    REQUIRE(info.rank + d.free_columns.size() == g.columns);
    REQUIRE(info.rank < g.original.size());
    REQUIRE(info.factor_terms <= info.rank * g.columns);
    REQUIRE(info.nonzeros == g.terms.size());
    REQUIRE_FALSE(g.original[d.pivots.front().original].right);
    const auto f = coordinates(g.columns);
    const auto r = free_part(d, f);
    const auto x = chart->position({d.id, r}, budget);
    REQUIRE(x);
    REQUIRE(free_part(d, *x) == r);
    all_zero(global.residual({g.id, *x}, budget));
    const auto tangent = chart->tangent({d.id, r}, budget);
    REQUIRE(tangent);
    REQUIRE(free_part(d, *tangent) == r);
    all_zero(global.apply({g.id, *tangent}, budget));
    const auto rhs = global.apply({g.id, f}, budget);
    REQUIRE(rhs);
    const auto y = chart->lift({d.id, r}, {d.id, *rhs}, budget);
    REQUIRE(y);
    REQUIRE(*y == f);
    const auto raw = coordinates(g.original.size());
    const auto force = global.transpose({g.id, raw}, budget);
    REQUIRE(force);
    REQUIRE(dot(f, *force) == dot(raw, *rhs));
    const auto dual = chart->transpose({d.id, f}, budget);
    REQUIRE(dual);
    REQUIRE(dot(*tangent, f) == dot(r, dual->free_force));
    auto reaction = global.transpose({g.id, dual->lambda}, budget);
    REQUIRE(reaction);
    REQUIRE(dot(*tangent, *reaction) == 0);
    for (std::size_t i = 0; i < d.free_columns.size(); ++i)
        plus(reaction->at(d.free_columns[i]), dual->free_force[i], 1);
    REQUIRE(*reaction == f);
    for (std::size_t i = 0; i < g.original.size(); ++i) {
        const auto& o = g.original[i];
        if (o.right && o.physical >= 4)
            REQUIRE(dual->lambda[i] == PgTriple{});
    }
    auto inconsistent = *rhs;
    inconsistent.front()[1] += Q(1, 1000000000);
    const auto failure = chart->lift({d.id, r}, {d.id, inconsistent}, budget);
    rejects(failure, Code::InvalidInput);
    REQUIRE(failure.error().id.has_value());
    REQUIRE(failure.error().component == 0);
    rejects(chart->tangent({g.id, r}, budget), Code::StaleGeneration);
    rejects(global.apply({d.id, f}, budget), Code::StaleGeneration);
    rejects(chart->transpose({d.id, r}, budget), Code::InvalidInput);
}
TEST_CASE("PG lift preserves the reduced width and action bound through every original row",
          "[pg][N4-04][SH-D05][SH-D06]") {
    const auto chart = PgSparseChart::prepare(cycle(), limits);
    REQUIRE(chart);
    const auto& d = chart->data();
    const auto& g = chart->equations().data();
    using Z = boost::multiprecision::cpp_int;
    PgValues q(g.columns);
    for (unsigned j = 0; j < g.columns; ++j)
        q[j] = {Q(1 + j, Z(1) << 521), -Q(7 + 3 * j, (Z(1) << 431) - 1), Q((Z(1) << 257) + j, 17)};
    const auto free = free_part(d, q);
    const auto rhs = chart->equations().apply({g.id, q}, budget);
    REQUIRE(rhs);
    // Independently count the reduced sums, including the intermediate
    // triangular solves and the products on all redundant rows.
    auto cap = budget;
    cap.integer_bits = 0;
    cap.actions = 5; // dimensions, two inputs and two storage reservations
    const auto measure = [&](const Q& x) {
        ++cap.actions;
        cap.integer_bits = std::max<std::uint64_t>(cap.integer_bits,
                                                   1 + boost::multiprecision::msb(denominator(x)));
        if (x != 0)
            cap.integer_bits = std::max<std::uint64_t>(
                cap.integer_bits, 1 + boost::multiprecision::msb(abs(numerator(x))));
    };
    const auto inspect = [&](const PgTriple& row) {
        for (const auto& x : row)
            measure(x);
    };
    const auto update = [&](PgTriple& y, const PgTriple& x, const Q& w) {
        measure(w);
        plus(y, x, w);
        inspect(y);
    };
    for (const auto& x : free)
        inspect(x);
    for (const auto& x : *rhs)
        inspect(x);
    auto solved = q;
    for (const auto& p : d.pivots) {
        auto& x = solved[p.column];
        x = rhs->at(p.original);
        for (const auto& t : p.lower)
            update(x, solved[d.pivots[t.column].column], -t.weight);
    }
    for (auto j = d.pivots.size(); j-- > 0;) {
        const auto& p = d.pivots[j];
        auto& x = solved[p.column];
        for (const auto& t : p.upper)
            if (t.column != p.column)
                update(x, solved[t.column], -t.weight);
        for (auto& v : x)
            v /= p.upper[p.diagonal].weight;
        inspect(x);
    }
    REQUIRE(solved == q);
    for (std::size_t i = 0; i < rhs->size(); ++i) {
        ++cap.actions;
        PgTriple row{};
        for (const auto& t : g.entries(i))
            update(row, q[t.column], t.weight);
        REQUIRE(row == rhs->at(i));
    }
    auto run = [&] { return chart->lift({d.id, free}, {d.id, *rhs}, cap); };
    const auto out = run();
    REQUIRE(out);
    REQUIRE(*out == q);
    --cap.actions;
    rejects(run(), Code::ResourceExceeded);
    ++cap.actions;
    --cap.integer_bits;
    rejects(run(), Code::ResourceExceeded);
}
TEST_CASE("PG dual and reactions recover a prescribed split including redundant rows",
          "[pg][N4-04][SH-D05][SH-D06]") {
    const auto chart = PgSparseChart::prepare(cycle(), limits);
    REQUIRE(chart);
    const auto& d = chart->data();
    const auto& g = chart->equations().data();
    // Prescribe lambda on the independent rows and an unrelated free
    // load. Use the original, unreduced C to construct the input.
    using Z = boost::multiprecision::cpp_int;
    PgValues lambda(g.original.size());
    for (const auto& p : d.pivots) {
        const auto j = p.original + 1;
        lambda[p.original] = {Q(j, Z(1) << 521), -Q(3 * j + 7, (Z(1) << 431) - 1),
                              Q((Z(1) << 257) + j, 17)};
    }
    const auto free = coordinates(d.free_columns.size());
    const auto support = chart->equations().transpose({g.id, lambda}, budget);
    REQUIRE(support);
    auto f = *support;
    for (std::size_t i = 0; i < free.size(); ++i)
        plus(f[d.free_columns[i]], free[i], 1);
    auto exact = budget;
    // Account for each intermediate reduced sum in the same sparse
    // order, without using the delayed reduction implementation.
    std::uint64_t peak{};
    const auto measure = [&](const Q& q) {
        peak = std::max<std::uint64_t>(peak, boost::multiprecision::msb(denominator(q)) + 1);
        if (q != 0)
            peak = std::max<std::uint64_t>(peak, boost::multiprecision::msb(abs(numerator(q))) + 1);
    };
    const auto inspect = [&](const PgTriple& a) {
        for (const auto& q : a)
            measure(q);
    };
    auto residual = f;
    for (const auto& v : residual)
        inspect(v);
    PgValues pivots(lambda.size());
    for (const auto& p : d.pivots) {
        auto& z = pivots[p.original];
        plus(z, residual[p.column], 1 / p.upper[p.diagonal].weight);
        inspect(z);
        for (const auto& t : p.upper)
            if (t.column != p.column) {
                measure(t.weight);
                plus(residual[t.column], z, -t.weight);
                inspect(residual[t.column]);
            }
    }
    for (auto i = d.pivots.size(); i-- > 0;) {
        const auto& p = d.pivots[i];
        for (const auto& t : p.lower) {
            measure(t.weight);
            auto& v = pivots[d.pivots[t.column].original];
            plus(v, pivots[p.original], -t.weight);
            inspect(v);
        }
    }
    REQUIRE(pivots == lambda);
    PgValues replay(g.columns);
    for (std::size_t i = 0; i < lambda.size(); ++i)
        for (const auto& t : g.entries(i)) {
            measure(t.weight);
            plus(replay[t.column], lambda[i], t.weight);
            inspect(replay[t.column]);
        }
    REQUIRE(replay == *support);
    exact.integer_bits = peak;
    const auto result = chart->reactions({d.id, f}, exact);
    REQUIRE(result);
    REQUIRE(result->dual.lambda == lambda);
    REQUIRE(result->dual.free_force == free);
    REQUIRE(result->support == *support);
    --exact.integer_bits;
    rejects(chart->reactions({d.id, f}, exact), Code::ResourceExceeded);
    rejects(chart->reactions({g.id, f}, budget), Code::StaleGeneration);
    std::stop_source cancel;
    cancel.request_stop();
    rejects(chart->reactions({d.id, f}, budget, cancel.get_token()), Code::Cancelled);
}
using Choice = std::tuple<bool, std::uint64_t, std::size_t, std::uint64_t, unsigned>;
std::vector<Choice> certify(const PgSparseChart& chart) {
    const auto& d = chart.data();
    const auto& g = chart.equations().data();
    std::vector<Choice> result;
    result.reserve(d.pivots.size());
    const auto owner = [&](unsigned j) {
        for (const auto& b : g.blocks)
            if (j >= b.offset && j - b.offset < b.columns)
                return std::pair{b.physical, j - b.offset};
        throw std::logic_error("column outside patch table");
    };
    // Independent expansion of each row of L U in the original coordinates.
    std::vector<unsigned> previous;
    for (const auto& p : d.pivots) {
        const auto& original = g.original[p.original];
        std::vector<Q> expected(g.columns), actual(g.columns);
        for (const auto& e : g.entries(p.original))
            expected[e.column] = e.weight;
        const auto key = owner(p.column);
        for (const auto& e : p.upper) {
            REQUIRE(owner(e.column) >= key);
            REQUIRE(e.weight != 0);
            actual[e.column] = e.weight;
        }
        REQUIRE(actual[p.column] != 0);
        for (const auto j : previous)
            REQUIRE(actual[j] == 0);
        previous.push_back(p.column);
        for (const auto& l : p.lower) {
            REQUIRE(l.column < result.size());
            for (const auto& u : d.pivots[l.column].upper)
                actual[u.column] += l.weight * u.weight;
        }
        REQUIRE(actual == expected);
        result.emplace_back(original.right.has_value(), original.physical, original.ordinal,
                            key.first, key.second);
    }
    REQUIRE(std::ranges::is_sorted(result));
    return result;
}
TEST_CASE("PG chart pivot and source choices survive reversed registration",
          "[pg][N4-04][SH-D05][SH-D06]") {
    // Without a support, the first row still contains both patch IDs.
    const auto a = patch(false), b = patch(true);
    const auto right = b.side();
    const auto joint = PgTrace::make(a.side(), &right, nullptr, budget);
    REQUIRE(joint);
    auto free_pair =
        PgGlobalConstraints::prepare(std::array{block(80, a), block(1, b)},
                                     std::array{PgConstraintSource{5, *joint, 0, 1}}, limits);
    REQUIRE(free_pair);
    const auto pair_chart = PgSparseChart::prepare(std::move(*free_pair), limits);
    REQUIRE(pair_chart);
    const auto pair_choices = certify(*pair_chart);
    REQUIRE_FALSE(pair_choices.empty());
    REQUIRE(std::get<3>(pair_choices.front()) == 1);
    const auto x = PgSparseChart::prepare(cycle(), limits);
    const auto y = PgSparseChart::prepare(cycle(true), limits);
    REQUIRE(x);
    REQUIRE(y);
    REQUIRE(x->data().id != y->data().id);
    REQUIRE(certify(*x) == certify(*y));
    const auto r = coordinates(x->data().free_columns.size());
    rejects(y->position({x->data().id, r}, budget), Code::StaleGeneration);
}
TEST_CASE("PG chart distinguishes dependent supports from contradictory data",
          "[pg][N4-04][SH-D05][SH-D06]") {
    const auto a = patch(false);
    const auto support = PgTrace::make(a.side(), nullptr, nullptr, budget);
    REQUIRE(support);
    auto moved = support->data().reference;
    const auto& translation = support->data().translation;
    for (std::size_t i = 0; i < translation.size(); ++i)
        moved.values[i][0] += translation[i] * Q(1, 1000000000);
    const auto offset = PgTrace::make(a.side(), nullptr, &moved, budget);
    REQUIRE(offset);
    const std::array patches{block(120, a)};
    const PgConstraintSource fixed{25, *support, 0, {}};
    const PgConstraintSource changed{26, *offset, 0, {}};
    auto inconsistent = PgGlobalConstraints::prepare(patches, std::array{fixed, changed}, limits);
    REQUIRE(inconsistent);
    const auto before = inconsistent->data().id;
    const auto error = PgSparseChart::prepare(std::move(*inconsistent), limits);
    rejects(error, Code::InvalidInput);
    REQUIRE(inconsistent->data().id == before);
    REQUIRE_FALSE(inconsistent->data().terms.empty());
    const auto same = PgGlobalConstraints::prepare(
        patches, std::array{fixed, PgConstraintSource{26, *support, 0, {}}}, limits);
    REQUIRE(same);
    REQUIRE(same->data().id != before);
    rejects(PgGlobalConstraints::prepare(patches, std::array{fixed, fixed}, limits),
            Code::InvalidInput);
    rejects(PgGlobalConstraints::prepare(std::array{block(120, a), block(120, a)},
                                         std::array{fixed}, limits),
            Code::InvalidInput);
    rejects(PgGlobalConstraints::prepare(patches, std::array{PgConstraintSource{1, *support, 0, 0}},
                                         limits),
            Code::InvalidInput);
    rejects(PgGlobalConstraints::prepare(
                patches, std::array{PgConstraintSource{1, *support, 1, {}}}, limits),
            Code::InvalidInput);
    auto translated = a.frame;
    translated.origin[0] += 1;
    rejects(PgGlobalConstraints::prepare(
                std::array{PgGlobalPatch{120, a.transform, a.partition, translated}},
                std::array{fixed}, limits),
            Code::StaleGeneration);
    for (auto field : {&PgChartLimits::sources, &PgChartLimits::patches}) {
        auto low = limits;
        low.*field = 0;
        rejects(PgGlobalConstraints::prepare(patches, std::array{fixed}, low),
                Code::ResourceExceeded);
    }
    auto low = limits;
    low.trace.nonzeros = 0;
    rejects(PgGlobalConstraints::prepare(patches, std::array{fixed}, low), Code::ResourceExceeded);
    auto idle = PgGlobalConstraints::prepare(patches, {}, limits);
    REQUIRE(idle);
    auto no_terms = limits;
    no_terms.factor_terms = 0;
    no_terms.pivots = 0;
    no_terms.row_terms = 0;
    const auto identity = PgSparseChart::prepare(std::move(*idle), no_terms);
    REQUIRE(identity);
    const auto& d = identity->data();
    REQUIRE(d.pivots.empty());
    const auto values = coordinates(d.free_columns.size());
    const auto x = identity->position({d.id, values}, budget);
    REQUIRE(x);
    REQUIRE(*x == values);
}
TEST_CASE("PG chart checks factor bounds and cancellation without consuming inputs",
          "[pg][N4-04][SH-D05][SH-D06]") {
    auto eq = cycle(true);
    const auto prepare = [&](PgChartLimits l, const std::stop_token& stop = {}) {
        return PgSparseChart::prepare(std::move(eq), l, stop);
    };
    const auto control = PgSparseChart::prepare(cycle(true), limits);
    REQUIRE(control);
    const auto& d = control->data();
    for (auto field :
         {&PgChartLimits::pivots, &PgChartLimits::row_terms, &PgChartLimits::factor_terms}) {
        auto small = limits;
        small.*field = 0;
        rejects(prepare(small), Code::ResourceExceeded);
    }
    for (auto field : {&PgTraceLimits::rows, &PgTraceLimits::nonzeros, &PgTraceLimits::integer_bits,
                       &PgTraceLimits::bytes, &PgTraceLimits::actions}) {
        auto small = limits;
        small.trace.*field = 0;
        rejects(prepare(small), Code::ResourceExceeded);
    }
    std::stop_source cancel; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    cancel.request_stop();
    const auto token = cancel.get_token();
    rejects(prepare(limits, token), Code::Cancelled);
    const auto r = coordinates(d.free_columns.size());
    rejects(control->position({d.id, r}, budget, token), Code::Cancelled);
    rejects(control->transpose({d.id, r}, budget, token), Code::Cancelled);
    auto exact = limits;
    exact.trace.actions = d.preparation.actions;
    exact.trace.bytes = d.preparation.bytes;
    exact.factor_terms = d.preparation.factor_terms;
    const auto retry = prepare(exact);
    REQUIRE(retry);
    REQUIRE(retry->data().id == d.id);
}
TEST_CASE("Initial PG increments preserve every joint and fixed support without projection",
          "[pg][FD-08][SH-D05][SH-D06]") {
    const auto chart = PgSparseChart::prepare(cycle(), limits);
    REQUIRE(chart);
    const auto& d = chart->data();
    const auto& g = chart->equations().data();
    const auto a = patch(false), b = patch(true);
    const Patches patches{block(42, b), block(77, a), block(9, b), block(1, a)};
    const auto r = coordinates(d.free_columns.size());
    auto u = r;
    for (auto& x : u)
        x[2] *= -3;
    const auto q = chart->position({d.id, r}, budget);
    const auto v = chart->tangent({d.id, u}, budget);
    REQUIRE(q);
    REQUIRE(v);
    std::vector<PgPatchIncrement> changes;
    PgPolynomialField shift;
    shift.r.push_back({{0, 0}, {1, 0, 0}});
    for (const auto& p : patches) {
        PgPolynomialField field;
        // Both sides vanish at the common edge, including the fixed trace.
        field.r.push_back({{1, 0}, {0, 1, 0}});
        if (p.physical == 77 || p.physical == 1)
            field.r.push_back({{0, 0}, {0, -1, 0}});
        auto change = initial_increment(p, field, field, budget);
        REQUIRE(change);
        changes.push_back(std::move(*change));
    }
    auto build = [&](const auto& fields, PgTraceLimits cap = budget, std::stop_token stop = {}) {
        return initial_on_chart(*chart, {d.id, r}, {d.id, u}, fields, cap, stop);
    };
    const auto out = build(changes);
    REQUIRE(out);
    REQUIRE(out->position != *q);
    REQUIRE(out->velocity != *v);
    REQUIRE(out->free_position == free_part(d, out->position));
    REQUIRE(out->free_velocity == free_part(d, out->velocity));
    for (std::size_t i = 0; i < changes.size(); ++i) {
        const auto& segment = g.blocks[i];
        for (unsigned j = 0; j < segment.columns; ++j) {
            const auto k = segment.offset + j;
            for (unsigned axis = 0; axis < 3; ++axis) {
                REQUIRE(out->position[k][axis] - q->at(k)[axis] ==
                        changes[i].field.displacement[j][axis]);
                REQUIRE(out->velocity[k][axis] - v->at(k)[axis] ==
                        changes[i].field.velocity[j][axis]);
            }
        }
    }
    all_zero(chart->equations().residual({g.id, out->position}, budget));
    all_zero(chart->equations().apply({g.id, out->velocity}, budget));
    auto reject = [](const auto& result, Code expected) {
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == expected);
    };
    auto bad = changes;
    bad.pop_back();
    reject(build(bad), Code::InvalidInput);
    bad = changes;
    bad[0] = bad[2];
    reject(build(bad), Code::InvalidInput);
    bad = changes;
    bad[0].basis[0] ^= 1;
    reject(build(bad), Code::StaleGeneration);
    reject(initial_on_chart(*chart, {g.id, r}, {d.id, u}, changes, budget), Code::StaleGeneration);
    bad = changes;
    const auto col = d.pivots.front().column;
    for (std::size_t j = 0; j < g.blocks.size(); ++j) {
        const auto& p = g.blocks[j];
        if (col >= p.offset && col - p.offset < p.columns)
            bad[j].field.velocity[col - p.offset][0] +=
                Q(1, boost::multiprecision::cpp_int(1) << 200);
    }
    const auto drift = build(bad);
    reject(drift, Code::InvalidInput);
    REQUIRE(std::string_view(drift.error().operation.data()) == "initial.velocity");
    bad.clear();
    for (const auto& p : patches) {
        auto item = initial_increment(p, shift, PgPolynomialField{}, budget);
        REQUIRE(item);
        bad.push_back(std::move(*item));
    }
    auto check_error = [&](bool joint) {
        const auto mismatch = build(bad);
        reject(mismatch, Code::InvalidInput);
        const auto& e = mismatch.error();
        REQUIRE(std::string_view(e.operation.data()) == "initial.position");
        REQUIRE(e.id);
        REQUIRE(e.component);
        const auto& row = g.original.at(static_cast<std::size_t>(*e.component));
        REQUIRE(row.physical == e.id->value);
        REQUIRE(row.right.has_value() == joint);
    };
    check_error(false);
    bad[0] = changes[0];
    check_error(true);
    auto small = budget;
    small.bytes = 1;
    reject(build(changes, small), Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    reject(build(changes, budget, stop.get_token()), Code::Cancelled);
    const auto retry = build(changes);
    REQUIRE(retry);
    REQUIRE(retry->position == out->position);
    REQUIRE(retry->velocity == out->velocity);
}
TEST_CASE("Initial point checks keep radical thickness terms across large offsets", "[pg][FD-08]") {
    const auto p = patch(false, {{{1, 0}, 1}});
    const std::array patches{block(51, p)};
    auto g = PgGlobalConstraints::prepare(patches, {}, limits);
    REQUIRE(g);
    auto chart = PgSparseChart::prepare(std::move(*g), limits);
    REQUIRE(chart);
    const auto id = chart->data().id;
    PgPolynomialField d, v;
    d.p.push_back({{0, 0}, {1, 0, 0}});
    d.c.push_back({{0, 0}, {2, 0, 0}});
    v.c.push_back({{0, 0}, {0, 0, -2}});
    const auto increment = initial_increment(patches.front(), d, v, budget);
    REQUIRE(increment);
    const std::array changes{*increment};
    const auto tr = p.transform.required(30);
    REQUIRE(tr);
    PgValues huge(chart->data().free_columns.size());
    const Q scale = boost::multiprecision::cpp_int(1) << 200;
    for (const auto& x : *tr)
        huge[x.column] = {scale * x.weight, 0, scale * x.weight};
    using Side = PgPointSide;
    using Kind = PgInitialQuantity;
    // H=L=1, g=2. At the faces delta x=1/4 +/- sqrt(2)/8.
    // At the layer interface zeta=3/4, delta vz=-9/64.
    std::array points{PgInitialPoint{51,
                                     Kind::Displacement,
                                     Side::Interior,
                                     Side::Upper,
                                     {Q(1, 4), Q(1, 2), 1},
                                     {Q(427, 1000), 0, 0},
                                     {Q(1, 1000), 0, 0}},
                      PgInitialPoint{51,
                                     Kind::Displacement,
                                     Side::Interior,
                                     Side::Lower,
                                     {Q(1, 4), Q(1, 2), -1},
                                     {Q(73, 1000), 0, 0},
                                     {Q(1, 1000), 0, 0}},
                      PgInitialPoint{51,
                                     Kind::Velocity,
                                     Side::Upper,
                                     Side::Interior,
                                     {0, Q(1, 4), Q(3, 4)},
                                     {0, 0, -Q(9, 64)},
                                     {}}};
    auto run = [&]() {
        return checked_initial(*chart, {id, huge}, {id, huge}, patches, changes, points, budget);
    };
    const auto valid = run();
    if (!valid)
        FAIL(valid.error().operation.data() << " " << static_cast<unsigned>(valid.error().code));
    REQUIRE(valid->position != huge);
    const auto saved = points;
    for (auto& point : points) {
        point.tolerance[0] = Q(1, 10000);
        if (point.quantity == Kind::Velocity)
            point.value[2] += 1 / scale;
        const auto result = run();
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::InvalidInput);
        REQUIRE(result.error().id);
        REQUIRE(result.error().id->value == 51);
        points = saved;
    }
    points[0].side_t = Side::Interior;
    REQUIRE_FALSE(run());
    points = saved;
    points[1].coordinates[2] = -2;
    REQUIRE_FALSE(run());
    points = saved;
    points[0].physical = 52;
    REQUIRE_FALSE(run());
    points = saved;
    const auto empty =
        checked_initial(*chart, {id, huge}, {id, huge}, patches, changes, {}, budget);
    REQUIRE(empty);
    REQUIRE(empty->position == valid->position);
    auto frame = p.frame;
    frame.origin[0] += 1;
    const std::array stale{PgGlobalPatch{51, p.transform, p.partition, frame}};
    const auto mismatch =
        checked_initial(*chart, {id, huge}, {id, huge}, stale, changes, points, budget);
    REQUIRE_FALSE(mismatch);
    REQUIRE(mismatch.error().code == Code::StaleGeneration);
    auto small = budget;
    small.rows = points.size() - 1;
    const auto over =
        checked_initial(*chart, {id, huge}, {id, huge}, patches, changes, points, small);
    REQUIRE_FALSE(over);
    REQUIRE(over.error().code == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = checked_initial(*chart, {id, huge}, {id, huge}, patches, changes, points,
                                           budget, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
}
} // namespace
