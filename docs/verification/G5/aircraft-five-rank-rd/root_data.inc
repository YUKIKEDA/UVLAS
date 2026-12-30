void write(unsigned size) {
    for (unsigned id = 0; id < size; ++id) {
        auto cols = local(id, true, true);
        if (id == 3) {
            auto d = PgDictionary::make(panel(0, id), {21, 933, 10000000, 1000000, 2000000000});
            if (!d)
                throw std::runtime_error("dictionary");
            const auto& cell = d->data().cells[0];
            for (unsigned j = 0; j < cols.size(); ++j) {
                auto add = [&](unsigned field, const Coefficients& p, const Q& factor) {
                    for (const auto& [key, v] : p) {
                        if (key.first >= 32 || key.second >= 32)
                            throw std::runtime_error("degree");
                        cols[j][(1U << 24) + field * 1024 + 32 * key.first + key.second] +=
                            v * factor;
                    }
                };
                auto& x = cell.columns[j];
                add(0, x.r, 1);
                add(1, x.p, Q(1, 75));
                add(2, x.c, Q(1, 11250));
            }
        }
        for (const auto& t : cols) {
            for (auto& [k, v] : integral(t, false)) {
                const auto key = k < 16384 ? k + id * 16384 : (k < (1U << 24) ? 80 * 16384 + k : k);
                std::cout << key << ' ' << v << ' ';
            }
            std::cout << '\n';
        }
        std::cout << "panel " << id << std::endl;
    }
}
}
int main() {
    write(15);
}
