void run(unsigned begin) {
    for (unsigned index = begin; index < begin + 20; ++index) {
        auto cols = local(index, true, true);
        for (const auto& col : cols) {
            for (const auto& [i, x] : integral(col, false)) {
                const auto key = i < 16384 ? i + index * 16384 : 80 * 16384 + i;
                std::cout << key << ' ' << x << ' ';
            }
            std::cout << '\n';
        }
        std::cout << "panel " << index << std::endl;
    }
}
}
int main(int argc, char** argv) {
    if (argc != 2)
        return 2;
    unsigned i = std::stoul(argv[1]);
    if (i % 20 || i >= 80)
        return 2;
    run(i);
}
