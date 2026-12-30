#include "structure/pg_dictionary.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
namespace {
using namespace uvlas::structure;
using Q = Rational;
using Z = boost::multiprecision::cpp_int;
using Sparse = std::map<unsigned, Z>;
using Terms = std::map<unsigned, Q>;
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
struct Edge {
    std::vector<Terms>& cols;
    unsigned offset;
    bool skip;
    std::array<std::vector<Q>, 22> u, v;
    std::map<Power, std::vector<Q>> transform;
    static void fill(std::array<std::vector<Q>, 22>& powers, const Q& x, const Q& slope) {
        powers[0] = {1};
        for (unsigned i = 1; i < powers.size(); ++i) {
            const auto& last = powers[i - 1];
            auto& row = powers[i];
            row.resize(last.size() + (slope != 0 ? 1U : 0U));
            for (unsigned j = 0; j < last.size(); ++j) {
                row[j] += last[j] * x;
                if (slope != 0)
                    row[j + 1] += last[j] * slope;
            }
        }
    }
    const std::vector<Q>& map(Power key) {
        auto& out = transform[key];
        if (out.empty()) {
            auto& a = u.at(key.first);
            auto& b = v.at(key.second);
            out.resize(a.size() + b.size() - 1);
            for (unsigned i = 0; i < a.size(); ++i)
                for (unsigned j = 0; j < b.size(); ++j)
                    out[i + j] += a[i] * b[j];
        }
        return out;
    }
    void add(const PgCell& cell, const Q& x, const Q& dx, const Q& y, const Q& dy, int sign) {
        fill(u, x, dx);
        fill(v, y, dy);
        for (unsigned j = 0; j < cell.columns.size(); ++j) {
            auto& out = cols[j];
            auto field = [&](const Coefficients& values, unsigned f) {
                for (const auto& [key, value] : values) {
                    const auto& polynomial = map(key);
                    if (polynomial.size() > 32)
                        throw std::runtime_error("degree");
                    for (unsigned k = 0; k < polynomial.size(); ++k)
                        if (polynomial[k] != 0)
                            out[offset + f * 32 + 31 - k] += sign * polynomial[k] * value;
                }
            };
            auto& col = cell.columns[j];
            if (!skip)
                field(col.r, 1);
            field(col.p, 0);
            field(col.c, 2);
        }
    }
};

std::vector<Terms> local(unsigned index, bool support, bool original) {
    const unsigned i = index / 4, j = index % 4;
    const auto dict = PgDictionary::make(panel(i, j), {21, 933, 10000000, 1000000, 2000000000});
    if (!dict)
        throw std::runtime_error("dictionary");
    const auto& cells = dict->data().cells;
    std::vector<Terms> cols(cells.front().columns.size());
    auto edge = [&](unsigned side, unsigned piece, bool skip) {
        return Edge{cols, side * 1024 + piece * 128, skip, {}, {}, {}};
    };
    // The side index is defined by its upper or right cell.
    const Q shrink(1, 32 - i);
    for (unsigned t = 0; t < 4; ++t) {
        if (j > 0)
            edge(2 * index + 1, t, !original && j == 1).add(cells[t], -1, 0, 0, 1, -1);
        if (j < 3)
            edge(2 * index + 3, t, !original && j == 0)
                .add(cells[12 + t], 1 - shrink * (2 * t + 1), -shrink, 0, 1, 1);
    }
    for (unsigned s = 0; s < 4; ++s) {
        if (i > 0 || support) {
            const unsigned piece = i == 0 ? s : 2 * s;
            edge(2 * index, piece, false).add(cells[4 * s], 0, 1, -1, 0, -1);
            if (i > 0 && s > 0)
                edge(2 * index, piece - 1, false).add(cells[4 * s], 0, 1, -1, 0, -1);
        }
        if (i < 15) {
            const auto top = 2 * index + 8;
            const auto& cell = cells[4 * s + 3];
            edge(top, 2 * s, false).add(cell, -shrink * (2 * s + 1), 1 - shrink, 1, 0, 1);
            if (s < 3)
                edge(top, 2 * s + 1, false)
                    .add(cell, 2 - shrink * (2 * s + 3), 1 - shrink, 1, 0, 1);
        }
    }
    return cols;
}

constexpr unsigned prime = 2147483647;
Z normalize(Z x) {
    x %= prime;
    if (x < 0)
        x += prime;
    return x;
}

void primitive(Sparse& col) {
    Z d = 0;
    for (const auto& item : col) {
        d = gcd(d, item.second);
        if (d == 1)
            return;
    }
    if (d != 0)
        for (auto& item : col)
            item.second /= d;
}

Sparse integral(const Terms& terms, bool modular) {
    Sparse col;
    Z multiplier = 1;
    for (const auto& [k, x] : terms)
        if (x != 0)
            multiplier = lcm(multiplier, denominator(x));
    if (modular && normalize(multiplier) == 0)
        throw std::runtime_error("prime");
    for (const auto& [k, x] : terms)
        if (x != 0) {
            Z y = numerator(x) * (multiplier / denominator(x));
            if (modular)
                y = normalize(y);
            if (y != 0)
                col[k] = y;
        }
    if (!modular)
        primitive(col);
    return col;
}
void cancel(Sparse& col, const Sparse& old, bool modular) {
    Z a = col.begin()->second, b = old.begin()->second;
    if (!modular) {
        const Z d = gcd(a, b);
        a /= d;
        b /= d;
    }
    for (auto& item : col)
        item.second *= b;
    for (const auto& [i, z] : old)
        col[i] -= a * z;
    if (modular)
        for (auto& item : col)
            item.second = normalize(item.second);
    std::erase_if(col, [](const auto& p) { return p.second == 0; });
    if (!modular)
        primitive(col);
}
void rank(bool support, bool original, bool modular) {
    std::map<unsigned, Sparse> pivots;
    for (unsigned index = 0; index < 64; ++index) {
        auto cols = local(index, support, original);
        std::stable_sort(cols.begin(), cols.end(),
                         [](const Terms& a, const Terms& b) { return a.size() < b.size(); });
        for (const auto& terms : cols) {
            auto x = integral(terms, modular);
            while (!x.empty()) {
                auto k = x.begin()->first;
                auto pivot = pivots.find(k);
                if (pivot == pivots.end()) {
                    pivots.emplace(k, std::move(x));
                    break;
                }
                cancel(x, pivot->second, modular);
            }
        }
        std::cout << index << "," << pivots.size() << std::endl;
    }
}
} // namespace
int main(int argc, char** argv) {
    if (argc != 4)
        return 2;
    rank(std::stoi(argv[1]) != 0, std::stoi(argv[2]) != 0, std::stoi(argv[3]) != 0);
}
