struct Selection {
    std::vector<Terms> cols;
    unsigned degree{};
    explicit Selection(std::size_t count) : cols(count) {}
    void add(const PgCell& cell) {
        for (unsigned k = 0; k < cell.columns.size(); ++k) {
            auto record = [&](const Coefficients& data, unsigned f) {
                for (const auto& [index, value] : data) {
                    auto [i, j] = index;
                    if (i + j > 18)
                        throw std::runtime_error("degree");
                    const unsigned code = (((cell.s * 4 + cell.t) * 3 + f) * 19 + i) * 19 + j;
                    if (value != 0) {
                        degree = std::max(degree, static_cast<unsigned>(i + j));
                        cols[k][code] = value;
                    }
                }
            };
            const auto& v = cell.columns[k];
            record(v.r, 0);
            record(v.p, 1);
            record(v.c, 2);
        }
    }
    unsigned rank(bool modular) const {
        std::map<unsigned, Sparse> bank;
        for (const auto& v : cols) {
            auto x = integral(v, modular);
            while (!x.empty()) {
                auto k = x.begin()->first;
                auto it = bank.find(k);
                if (it == bank.end()) {
                    bank.emplace(k, std::move(x));
                    break;
                }
                cancel(x, it->second, modular);
            }
        }
        return static_cast<unsigned>(bank.size());
    }
};
void run(const Q& width, const Q& x0) {
    PgGraph g{2, x0, width, 0, {}};
    const auto dict = PgDictionary::make(g, {21, 933, 10000000, 1000000, 2000000000});
    if (!dict)
        throw std::runtime_error("dictionary");
    const auto& cells = dict->data().cells;
    auto measure = [&](unsigned mask) {
        Selection s(cells.front().columns.size());
        for (const auto& cell : cells)
            if (mask & (1U << (cell.s * 4 + cell.t)))
                s.add(cell);
        auto r = s.rank(false);
        if (s.rank(true) != r)
            throw std::runtime_error("modular disagreement");
        std::cout << width << "," << x0 << "," << mask << "," << s.cols.size() << "," << s.degree
                  << "," << r << std::endl;
    };
    for (unsigned i = 0; i < 16; ++i)
        measure(1U << i);
    for (unsigned mask : {0x8888U, 0x1111U, 0x000fU, 0xf000U, 0xffffU})
        measure(mask);
}
}
int main() {
    std::cout << "width,origin,mask,columns,degree,rank\n";
    run(1, 0);
    run(Q(9, 4), Q(-2, 5));
}
