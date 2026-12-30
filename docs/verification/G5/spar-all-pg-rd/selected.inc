void collect(unsigned i, unsigned j) {
    auto dict = PgDictionary::make(panel(i, j), {21, 933, 10000000, 1000000, 2000000000});
    if (!dict)
        throw std::runtime_error("dictionary");
    const std::array<PgPoint, 4> polygon{{{0, 0}, {1, 0}, {Q(31 - i, 32 - i), 1}, {0, 1}}};
    auto rank = PgRank::make(*dict, polygon,
                             {16, 1000, 100000000000ULL, 128, 4, PgRank::denominator_bytes()});
    if (!rank)
        throw std::runtime_error("rank");
    const auto& data = rank->data();
    if (data.selected.size() != (j ? 325U : 295U))
        throw std::runtime_error("count");
    unsigned column = 0;
    for (unsigned id : data.selected) {
        Terms poly;
        for (const auto& weight : data.maps[id]) {
            for (const auto& cell : dict->data().cells) {
                auto add = [&](unsigned component, const Coefficients& values) {
                    for (const auto& [key, x] : values) {
                        if (key.first >= 32 || key.second >= 32)
                            throw std::runtime_error("degree");
                        unsigned term = ((cell.s * 4 + cell.t) * 3 + component) * 1024 +
                                        32 * key.first + key.second;
                        poly[term] += weight.weight * x;
                    }
                };
                const auto& p = cell.columns[weight.column];
                add(0, p.r);
                add(1, p.p);
                add(2, p.c);
            }
        }
        Q scale(0);
        for (const auto& [key, x] : poly)
            if (abs(x) > scale)
                scale = abs(x);
        if (scale == 0)
            throw std::runtime_error("empty column");
        for (const auto& [key, x] : poly) {
            if (x == 0)
                continue;
            double value = static_cast<double>(x / scale);
            if (!std::isfinite(value) || value == 0)
                throw std::runtime_error("projection");
            std::cout << column << ' ' << key << ' ' << value << '\n';
        }
        ++column;
    }
    std::cerr << 4 * i + j << ' ' << column << std::endl;
}
}
int main() {
    std::cout.precision(17);
    for (unsigned i = 0; i < 16; ++i)
        for (unsigned j = 0; j < 4; ++j)
            collect(i, j);
}
