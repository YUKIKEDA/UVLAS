unsigned volume(const std::vector<PgCell>& cells) {
    Echelon v;
    for (unsigned id = 0; id < cells.front().columns.size(); ++id) {
        Mod x;
        for (const auto& cell : cells) {
            auto add = [&](const Coefficients& values, unsigned field) {
                for (const auto& [key, value] : values) {
                    if (key.first >= 32 || key.second >= 32)
                        throw std::runtime_error("degree");
                    auto code =
                        ((4 * cell.s + cell.t) * 3 + field) * 1024 + key.first * 32 + key.second;
                    auto y = static_cast<std::int64_t>(normalize(numerator(value)));
                    if (!y)
                        continue;
                    auto base = static_cast<std::int64_t>(normalize(denominator(value)));
                    if (base == 0)
                        throw std::runtime_error("prime");
                    for (unsigned n = prime - 2; n; n >>= 1) {
                        if (n & 1)
                            y = y * base % prime;
                        base = base * base % prime;
                    }
                    x[code] = y;
                }
            };
            auto& p = cell.columns[id];
            add(p.r, 0);
            add(p.p, 1);
            add(p.c, 2);
        }
        insert(v, std::move(x));
    }
    return static_cast<unsigned>(v.size());
}
void write(const Strip& g) {
    for (unsigned j = 0; j < g.cols; ++j) {
        if (!g.tail && 4 * j <= g.cols && 4 * (j + 1) >= g.cols)
            continue;
        auto d = PgDictionary::make(g.graph(j), {21, 933, 10000000, 1000000, 2000000000});
        if (!d)
            throw std::runtime_error("dictionary");
        const auto& cells = d->data().cells;
        std::vector<Terms> cols(cells.front().columns.size());
        auto edge = [&](unsigned side, unsigned piece) {
            return Edge{cols, side * 512 + piece * 128, false, {}, {}, {}};
        };
        for (unsigned k = 0; k < 4; ++k) {
            edge(3 * j, k).add(cells[4 * k], 0, 1, -1, 0, -1);
            edge(3 * j + 1, k).add(cells[4 * k + 3], 0, 1, 1, 0, 1);
            if (j > 0)
                edge(3 * j - 1, k).add(cells[k], -1, 0, 0, 1, -1);
            if (j + 1 < g.cols)
                edge(3 * j + 2, k)
                    .add(cells[12 + k], 1 - g.shrink * (2 * k + 1), -g.shrink, 0, 1, 1);
        }
        for (const auto& col : cols) {
            for (const auto& [i, x] : integral(col, false))
                std::cout << i << ' ' << x << ' ';
            std::cout << '\n';
        }
        std::cout << "panel " << j << " " << volume(cells) << std::endl;
    }
    std::cout << "end " << g.tail << " " << g.rows << " " << g.cols << " " << g.i << std::endl;
}
}
int main() {
    unsigned t, m, n, i;
    while (std::cin >> t >> m >> n >> i)
        write(Strip(t != 0, m, n, i));
}
