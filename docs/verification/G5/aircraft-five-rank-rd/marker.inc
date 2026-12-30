std::map<unsigned, Terms> basis;
void input() {
    unsigned a, b;
    Z top, bottom;
    while (std::cin >> a >> b >> top >> bottom) {
        if (b >= 256 || a >= 3072 || bottom <= 0)
            throw std::runtime_error("invalid remainder");
        basis[a][b] = Q(top, bottom);
    }
    if (!std::cin.eof())
        throw std::runtime_error("input");
}
void append(Terms& column, unsigned key, const Q& scale) {
    for (const auto& [k, v] : basis.at(key))
        column[(1U << 21) + k] += scale * v;
}
