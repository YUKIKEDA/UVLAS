using Mod = std::map<unsigned, std::int64_t>;
using Echelon = std::map<unsigned, Mod>;

bool insert(Echelon& bank, Mod x) {
    while (!x.empty()) {
        auto pos = bank.find(x.begin()->first);
        if (pos == bank.end()) {
            auto key = x.begin()->first;
            bank.emplace(key, std::move(x));
            return true;
        }
        const auto& prev = pos->second;
        const auto a = x.begin()->second, b = prev.begin()->second;
        for (auto& [k, v] : x)
            v = (v * b) % prime;
        for (const auto& [k, v] : prev) {
            auto& y = x[k];
            y = (y - a * v) % prime;
            if (!y)
                x.erase(k);
        }
    }
    return false;
}
Mod reduce(const Sparse& x) {
    Mod col;
    for (const auto& [k, v] : x) {
        auto y = static_cast<std::int64_t>(normalize(v));
        if (y)
            col[k] = y;
    }
    return col;
}
void panel_data(unsigned index, const std::string& base) {
    const unsigned i = index / 4, j = index % 4;
    auto d = PgDictionary::make(panel(i, j), {21, 933, 10000000, 1000000, 2000000000});
    if (!d)
        throw std::runtime_error("dictionary");
    auto traces = local(index, true, true);
    std::vector<Sparse> coeff;
    std::vector<unsigned> order;
    for (unsigned id = 0; id < traces.size(); ++id) {
        Terms b;
        for (const auto& cell : d->data().cells) {
            auto add = [&](unsigned component, const Coefficients& values, const Q& scale) {
                for (const auto& [key, x] : values) {
                    if (key.first >= 32 || key.second >= 32)
                        throw std::runtime_error("degree");
                    unsigned term = ((cell.s * 4 + cell.t) * 3 + component) * 1024 +
                                    32 * key.first + key.second;
                    b[term] += scale * x;
                }
            };
            const auto& p = cell.columns[id];
            add(0, p.r, 1);
            add(1, p.p, Q(1, 75));
            add(2, p.c, Q(1, 11250));
        }
        coeff.push_back(integral(b, false));
        order.push_back(id);
    }
    std::stable_sort(order.begin(), order.end(),
                     [&](unsigned a, unsigned b) { return coeff[a].size() < coeff[b].size(); });
    Echelon bank;
    std::ofstream text(base + ".vol");
    std::ofstream constraints(base + ".mod");
    for (auto id : order) {
        const auto& p = coeff[id];
        if (!insert(bank, reduce(p)))
            continue;
        for (const auto& [k, v] : p)
            text << k << ' ' << v << ' ';
        text << '\n';
        for (const auto& [k, v] : integral(traces[id], true))
            constraints << k << ' ' << v << ' ';
        constraints << '\n';
    }
    if (bank.size() != (j ? 325U : 295U) || !text || !constraints)
        throw std::runtime_error("selection");
    std::cerr << index << " " << bank.size() << std::endl;
}
}
int main(int argc, char** argv) {
    if (argc != 4)
        return 2;
    for (auto i = std::stoul(argv[2]); i < 64; i += std::stoul(argv[3]))
        panel_data(static_cast<unsigned>(i), std::string(argv[1]) + "/" + std::to_string(i));
}
