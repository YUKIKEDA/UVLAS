using Matrix = std::vector<Mod>;
Matrix row(const std::string& base, unsigned i) {
    Matrix columns;
    for (unsigned j = 0; j < 4; ++j) {
        std::ifstream input(base + "/" + std::to_string(4 * i + j) + ".mod");
        std::string line;
        while (std::getline(input, line)) {
            std::istringstream stream(line);
            auto& c = columns.emplace_back();
            unsigned key;
            long long value;
            while (stream >> key >> value)
                c[key] = value;
        }
    }
    if (columns.size() != 1270)
        throw std::runtime_error("count");
    std::stable_sort(columns.begin(), columns.end(),
                     [](const Mod& a, const Mod& b) { return a.size() < b.size(); });
    return columns;
}
int main(int argc, char** argv) {
    if (argc != 2)
        return 2;
    std::vector<Matrix> all;
    for (unsigned i = 0; i < 16; ++i)
        all.push_back(row(argv[1], i));
    for (unsigned i = 0; i < 16; ++i) {
        std::cout << i;
        for (unsigned keep = 0; keep < 3; ++keep) {
            Echelon bank;
            for (auto x : all[i]) {
                std::erase_if(x, [i, keep](auto& kv) {
                    unsigned key = kv.first;
                    if (key < 524288)
                        return false;
                    unsigned side = (key - 524288) / 1024;
                    if (side % 2)
                        return false;
                    return (keep == 0 || side / 8 != i + keep - 1);
                });
                insert(bank, std::move(x));
            }
            std::cout << ',' << bank.size();
        }
        Echelon bank;
        for (unsigned j = i; j < std::min(i + 4, 16U); ++j) {
            for (const auto& x : all[j])
                insert(bank, x);
            std::cout << ',' << 1270 * (j + 1 - i) - bank.size();
        }
        std::cout << std::endl;
    }
}
