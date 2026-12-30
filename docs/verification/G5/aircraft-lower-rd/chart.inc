struct Strip {
    bool tail;
    unsigned rows, cols, i;
    Q length, slope, c, shrink;
    Strip(bool t, unsigned m, unsigned n, unsigned j)
        : tail(t),
          rows(m),
          cols(n),
          i(j),
          length((t ? Q(1, 2) : Q(6, 5)) / m),
          slope(t ? Q(12, 125) : Q(1, 6)),
          c((t ? Q(4, 25) : Q(2, 5)) - j * length * slope),
          shrink(length * slope / c) {}
    PgGraph graph(unsigned j) const {
        const Q w = c / (cols * length), a = c * j / cols, r = j * slope / cols, h = tail ? 10 : 5;
        PgGraph g{2, 0, w, Q(tail ? 0x1.665a8349d55e1p-4 : 0x1.74b49cf3902d4p-2) - r, {}};
        g.height[Power{1, 0}] = w * (c - 2 * a) / h;
        g.height[Power{0, 1}] = (tail ? Q(0) : Q(1, 25)) + (-r * (c - 2 * a) - a * slope) / h;
        g.height[Power{2, 0}] = -length * w * w / h;
        if (j)
            g.height[Power{0, 2}] = length * r * (slope - r) / h;
        g.height[Power{1, 1}] = length * w * (2 * r - slope) / h;
        return g;
    }
};
