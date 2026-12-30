constexpr unsigned marker = 32768;
void collect(unsigned j, std::vector<Terms>& constraint, std::vector<Terms>& field) {
    auto orig = local(j, true, true);
    auto d = PgDictionary::make(panel(0, j), {21, 933, 10000000, 1000000, 2000000000});
    if (!d)
        throw std::runtime_error("dictionary");
    const std::array<PgPoint, 4> polygon{{{0, 0}, {1, 0}, {Q(31, 32), 1}, {0, 1}}};
    auto r =
        PgRank::make(*d, polygon, {16, 1000, 100000000000ULL, 128, 4, PgRank::denominator_bytes()});
    if (!r) {
        std::cerr << "rank failure " << static_cast<int>(r.error().code) << std::endl;
        throw std::runtime_error("rank");
    }
    const auto& data = r->data();
    if (data.selected.size() != (j ? 325U : 295U))
        throw std::runtime_error("count");
    for (unsigned id : data.selected) {
        auto& c = constraint.emplace_back();
        auto& b = field.emplace_back();
        for (const auto& w : data.maps[id]) {
            for (const auto& [key, q] : orig[w.column])
                c[key] += q * w.weight;
            for (const auto& cell : d->data().cells) {
                auto add = [&](unsigned component, const Coefficients& poly) {
                    for (const auto& [key, value] : poly) {
                        const unsigned index =
                            (((j * 4 + cell.s) * 4 + cell.t) * 3 + component) * 1024 +
                            key.first * 32 + key.second;
                        b[index] += value * w.weight;
                    }
                };
                const auto& col = cell.columns[w.column];
                add(0, col.r);
                add(1, col.p);
                add(2, col.c);
            }
        }
        std::erase_if(c, [](const auto& e) { return e.second == 0; });
        std::erase_if(b, [](const auto& e) { return e.second == 0; });
    }
    std::cerr << "patch " << j << " volume " << field.size() << std::endl;
}

void basis() {
    std::vector<Terms> c, b;
    for (unsigned j = 0; j < 4; ++j)
        collect(j, c, b);
    Z den = 1;
    for (const auto& col : b)
        for (const auto& [key, x] : col)
            den = lcm(den, denominator(x));
    std::vector<Sparse> vol(b.size());
    for (unsigned i = 0; i < b.size(); ++i)
        for (const auto& [key, x] : b[i])
            vol[i][key] = numerator(x) * (den / denominator(x));
    std::vector<unsigned> order(c.size());
    std::iota(order.begin(), order.end(), 0U);
    std::stable_sort(order.begin(), order.end(), [&](unsigned i, unsigned j) {
        return std::pair(c[i].size(), b[i].size()) < std::pair(c[j].size(), b[j].size());
    });
    b.clear();
    unsigned count = 0, done = 0;
    std::map<unsigned, Sparse> pivots;
    for (unsigned i : order) {
        c[i][marker + i] = 1;
        auto x = integral(c[i], false);
        while (!x.empty() && x.begin()->first < marker) {
            auto k = x.begin()->first;
            const auto it = pivots.find(k);
            if (it == pivots.end()) {
                pivots.emplace(k, std::move(x));
                x.clear();
                break;
            }
            cancel(x, it->second, false);
        }
        if (++done % 100 == 0)
            std::cerr << "columns " << done << " rank " << pivots.size() << std::endl;
        if (x.empty())
            continue;
        Terms residual;
        Sparse poly;
        for (const auto& [id, factor] : x) {
            for (const auto& [key, value] : c.at(id - marker))
                if (key < marker)
                    residual[key] += factor * value;
            for (const auto& [key, value] : vol.at(id - marker))
                poly[key] += factor * value;
        }
        for (const auto& [key, x0] : residual)
            if (x0 != 0)
                throw std::runtime_error("trace");
        std::erase_if(poly, [](const auto& e) { return e.second == 0; });
        if (poly.empty())
            throw std::runtime_error("empty");

        for (const auto& [key, v] : poly)
            std::cout << count << " " << key << " " << v << "\n";
        ++count;
    }
    if (pivots.size() + count != 1270)
        throw std::runtime_error("dimensions");
    std::cerr << "constraint " << pivots.size() << " kernel " << count << std::endl;
}
} // namespace

int main() {
    basis();
}
