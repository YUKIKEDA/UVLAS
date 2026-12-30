#include "structure/pg_dictionary.hpp"

#include <iostream>
#include <stdexcept>

namespace {
using namespace uvlas::structure;
using Q = Rational;
using Poly = Coefficients;
PgGraph panel(unsigned i, unsigned j) {
    const Q length(3, 40), c = Q(2, 5) - i * length / 6;
    const Q w = c / (4 * length), a = c * j / 4, r = Q(j, 24);
    PgGraph g{2, 0, w, Q(0x1.74b49cf3902d4p-2) - r, {}};
    g.height[Power{1, 0}] = w * (c - 2 * a) / 5;
    g.height[Power{0, 1}] = Q(1, 25) + (-r * (c - 2 * a) - a / 6) / 5;
    g.height[Power{2, 0}] = -length * w * w / 5;
    if (j)
        g.height[Power{0, 2}] = length * r * (Q(1, 6) - r) / 5;
    g.height[Power{1, 1}] = length * w * (2 * r - Q(1, 6)) / 5;
    return g;
}

void add(Poly& terms, const Poly& x, const Q& factor) {
    for (const auto& [key, a] : x)
        terms[key] += factor * a;
}
void clean(Poly& terms) {
    std::erase_if(terms, [](const auto& row) { return row.second == 0; });
}

void check(const PgDictionaryData& d, const PgCell& cell, bool reversed) {
    // The two interval end functions span every continuous linear hat.
    const unsigned n = d.graph.n;
    const Q offset(2 * cell.t + 1, 4 * n), slope(1, 4 * n);
    Poly expected{{{0, 0}, reversed ? 1 - offset : offset}, {{0, 1}, reversed ? -slope : slope}};
    const Q sign = reversed ? -1 : 1;
    Poly r, p, c;
    auto accumulate = [&](const PgColumn& column, const Q& factor) {
        add(r, column.r, factor);
        add(p, column.p, factor);
        add(c, column.c, factor);
    };
    if (reversed)
        for (const auto& weight : d.translation[0])
            accumulate(cell.columns.at(weight.column), -weight.weight / 4);
    for (const auto& weight : d.required[1])
        accumulate(cell.columns.at(weight.column), -sign * weight.weight / 4);
    const Q h(1, 75);
    for (const auto& column : cell.columns) {
        if (column.kind != PgKind::Quadratic)
            continue;
        const Q t(column.index % (n + 1), n);
        const Q value = reversed ? 1 - t : t;
        accumulate(column, 2 * value / (h * h));
    }
    auto match = [&](Poly x, const Q& factor) {
        add(x, expected, -factor);
        clean(x);
        if (!x.empty())
            throw std::runtime_error("intersection witness");
    };
    match(r, Q(-1, 4));
    match(p, 0);
    match(c, 2 / (h * h));
    add(r, c, h * h / 8);
    clean(r);
    if (!r.empty())
        throw std::runtime_error("trace");
}
} // namespace

int main() {
    unsigned count = 0;
    for (unsigned i = 0; i < 16; ++i) {
        for (unsigned j = 0; j < 4; ++j) {
            const auto d =
                PgDictionary::make(panel(i, j), {21, 933, 10000000, 1000000, 2000000000});
            if (!d)
                throw std::runtime_error("input");
            for (const auto& cell : d->data().cells)
                for (bool reversed : {true, false}) {
                    check(d->data(), cell, reversed);
                    ++count;
                }
        }
    }
    std::cout << "{\"verified\":" << count << "}\n";
    return count == 2048 ? 0 : 1;
}
