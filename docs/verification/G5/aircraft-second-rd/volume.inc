std::map<unsigned, Sparse> bank;
for (auto id : order) {
    auto x = std::move(coeff[id]);
    while (!x.empty()) {
        const auto row = x.begin()->first;
        auto old = bank.find(row);
        if (old == bank.end()) {
            bank.emplace(row, std::move(x));
            break;
        }
        cancel(x, old->second, modular);
    }
}
std::cout << index << "," << bank.size() << std::endl;
}
}
int main(int argc, char** argv) {
    if (argc != 4)
        return 2;
    const unsigned start = std::stoul(argv[1]), stride = std::stoul(argv[2]);
    if (!stride || start >= stride || stride > count)
        return 2;
    for (unsigned i = start; i < count; i += stride)
        panel_data(i, std::stoi(argv[3]) != 0);
}
