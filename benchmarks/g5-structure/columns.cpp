#include "structure/pg_rank.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace {
using namespace uvlas::structure;
using Q = Rational;
struct Block {
    const char* name;
    unsigned rows, columns;
};
constexpr std::array blocks{Block{"main", 16, 4}, Block{"tail", 7, 4}, Block{"web", 17, 1},
                            Block{"rib1", 6, 1},  Block{"rib2", 5, 1}, Block{"rib3", 5, 1}};
constexpr unsigned n = 2;
constexpr unsigned original =
    (n + 2) * (n + 2) + 1 + (2 * n + 1) * (2 * n + 1) + 3 + 96 * n + (n + 1) * (n + 1);
struct Skin {
    PgGraph graph;
    std::array<PgPoint, 4> domain;
};

Q power_of(const Q& value, unsigned exponent) {
    Q product = 1;
    for (unsigned i = 0; i < exponent; ++i)
        product *= value;
    return product;
}
Skin skin(bool mainwing, unsigned i, unsigned ns, unsigned j, unsigned nc) {
    // Local frame origin on the skin at the inboard, low-eta corner.
    // Reference length dy. Use the full inboard width for the background.
    const Q dy = (mainwing ? Q(6, 5) : Q(1, 2)) / ns;
    const Q y = dy * i;
    const Q k = mainwing ? Q(1, 6) : Q(12, 125);
    const Q c = (mainwing ? Q(2, 5) : Q(4, 25)) - k * y;
    const Q rise = mainwing ? Q(1, 25) : Q(0);
    const Q b = (mainwing ? Q(1, 5) : Q(1, 10)) / dy;
    const Q w = c / nc;
    const Q a = w * j;
    const Q u = k * dy;
    const Q v = u * j / nc;
    // Explicit nearest binary64 sweep slopes. All further operations are rational.
    const Q shear = mainwing ? Q(0x1.74b49cf3902d4p-2) : Q(0x1.665a8349d55e1p-4);
    PgGraph g{n,
              0,
              w / dy,
              shear - v / dy,
              {{{1, 0}, b * w * (c - 2 * a)},
               {{0, 1}, rise + b * (-v * (c - a) - a * (u - v))},
               {{2, 0}, -b * w * w},
               {{1, 1}, b * w * (2 * v - u)},
               {{0, 2}, b * v * (u - v)}}};
    std::erase_if(g.height, [](const auto& x) { return x.second == 0; });
    // Check the original A5-04 equations at corners, edge midpoints and center.
    for (unsigned r = 0; r < 3; ++r)
        for (unsigned h = 0; h < 3; ++h) {
            const Q t(r, 2), fraction(h, 2), chord = c - u * t;
            const Q s = fraction * chord / c;
            const Q distance = chord * (j + fraction) / nc;
            Q z = 0;
            for (const auto& [power, value] : g.height)
                z += value * power_of(s, power.first) * power_of(t, power.second);
            if (dy * (g.width * s + g.sweep * t) != shear * dy * t + distance - a ||
                z != rise * t + b * (distance * (chord - distance) - a * (c - a)))
                throw std::runtime_error("skin coordinate mismatch");
        }
    return {std::move(g), {{{0, 0}, {1, 0}, {1 - u / c, 1}, {0, 1}}}};
}
void measure(const Block& block, unsigned i, unsigned j, bool reuse, bool single = false) {
    const bool mainwing = std::string_view(block.name) == "main";
    std::cout << block.name << "," << i << "," << j << "," << original;
    if (!mainwing && std::string_view(block.name) != "tail") {
        // No polygonal replacement of the curved traces of the vertical faces.
        std::cout << ",NA,curved_boundary\n";
        return;
    }
    const auto patch = skin(mainwing, i, block.rows, j, block.columns);
    const auto d = PgDictionary::make(patch.graph, {21, 933, 10000000, 1000000, 2000000000});
    if (!d || d->data().original_columns != original || d->data().cells.size() != 4 * n * n)
        throw std::runtime_error("dictionary failed");
    std::cout << "," << d->data().cells.front().columns.size() << ",";
    if (single || (mainwing && i == 0 && j == 0)) {
        const auto bytes = reuse ? PgRank::denominator_bytes() : 0;
        const auto r = PgRank::make(*d, patch.domain, {16, 1000, 100000000000ULL, 128, 4, bytes});
        if (single) {
            if (r)
                std::cout << r->data().basis.size() << "," << r->data().digits << ","
                          << r->data().prime << "," << r->data().actions << "\n";
            else if (r.error().code == uvlas::numeric::Code::RankUnresolved)
                std::cout << "RankUnresolved,NA,NA,NA\n";
            else if (r.error().code == uvlas::numeric::Code::ResourceExceeded)
                std::cout << "ResourceExceeded,NA,NA,NA\n";
            else
                throw std::runtime_error("unexpected rank failure");
            return;
        }
        if (r && reuse)
            std::cerr << "denominator_bytes=" << bytes << " digits=" << r->data().digits
                      << " prime=" << r->data().prime << " actions=" << r->data().actions << "\n";
        if (r)
            std::cout << r->data().basis.size();
        else if (r.error().code == uvlas::numeric::Code::RankUnresolved)
            std::cout << "RankUnresolved";
        else
            throw std::runtime_error("unexpected rank failure");
    } else
        std::cout << "unmeasured";
    std::cout << "\n";
}
} // namespace

int main(int argc, char** argv) try {
    if (argc == 2 && std::string_view(argv[1]) == "--skin") {
        std::string name, extra;
        unsigned row, rows, col, cols;
        if (!(std::cin >> name >> row >> rows >> col >> cols) || std::cin >> extra ||
            !std::cin.eof())
            throw std::runtime_error("expected a single skin patch");
        const auto& block = name == "main" ? blocks[0] : blocks[1];
        if (name != block.name || rows != block.rows || cols != block.columns || row >= rows ||
            col >= cols)
            throw std::runtime_error("invalid candidate 01 skin patch");
        measure(block, row, col, true, true);
        return 0;
    }
    const bool reuse = argc == 2 && std::string_view(argv[1]) == "--reuse-denominator";
    if (argc != 1 && !reuse)
        throw std::runtime_error("expected [--reuse-denominator|--skin]");
    std::cout << "patch,i,j,raw_scalar,with_anchor_scalar,local_rank\n";
    for (const auto& block : blocks)
        for (unsigned i = 0; i < block.rows; ++i)
            for (unsigned j = 0; j < block.columns; ++j) {
                std::string name;
                unsigned row, rows, col, cols;
                if (!(std::cin >> name >> row >> rows >> col >> cols) || name != block.name ||
                    i != row || j != col || rows != block.rows || cols != block.columns)
                    throw std::runtime_error("expected candidate 01");
                measure(block, i, j, reuse);
            }
    std::string extra;
    if (std::cin >> extra || !std::cin.eof())
        throw std::runtime_error("unexpected input");
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
