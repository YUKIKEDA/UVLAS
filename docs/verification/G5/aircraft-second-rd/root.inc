unsigned compute(bool with_cell) {
    auto dict = PgDictionary::make(panel(0, 3), {21, 933, 10000000, 1000000, 2000000000});
    if (!dict)
        throw std::runtime_error("dictionary");
    const auto& cells = dict->data().cells;
    std::vector<Terms> cols(cells.front().columns.size());
    for (unsigned s = 0; s < 4; ++s) {
        Edge{cols, 128 * s, false, {}, {}, {}}.add(cells[4 * s], 0, 1, -1, 0, 1);
    }
    if (with_cell) {
        const auto& cell = cells[12];
        if (cell.s != 3 || cell.t != 0)
            throw std::runtime_error("cell");
        for (unsigned i = 0; i < cols.size(); ++i) {
            auto add = [&](unsigned field, const Coefficients& values) {
                for (const auto& [key, value] : values) {
                    if (key.first >= 32 || key.second >= 32)
                        throw std::runtime_error("degree");
                    cols[i][(field + 1) * 1024 + key.first * 32 + key.second] += value;
                }
            };
            const auto& column = cell.columns[i];
            add(0, column.r);
            add(1, column.p);
            add(2, column.c);
        }
    }
    std::stable_sort(cols.begin(), cols.end(),
                     [](const Terms& a, const Terms& b) { return a.size() < b.size(); });
    std::map<unsigned, Sparse> pivots;
    for (const auto& terms : cols) {
        auto x = integral(terms, false);
        while (!x.empty()) {
            auto k = x.begin()->first;
            auto prev = pivots.find(k);
            if (prev == pivots.end()) {
                pivots.emplace(k, std::move(x));
                break;
            }
            cancel(x, prev->second, false);
        }
    }
    return static_cast<unsigned>(pivots.size());
}
}
int main() {
    std::cout << "{\"root\":" << compute(false) << ",\"combined\":" << compute(true) << "}\n";
}
