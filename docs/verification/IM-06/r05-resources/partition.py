"""R10: independent integer evaluation of the R-05 partition budget on x86-64."""

from math import comb

# graph subdivisions, input points, segments, source scalars, largest input bit count
n, points, segments, scalars, bits = 1, 16, 14, 38, 16
r = segments + 2 * points + 4 * n - 2
lines = r + 4
edges = 2 * lines**2
pieces = 1 + comb(r + 1, 2)
intersections = comb(lines, 2)
j = scalars + 24 + 3 * lines + 2 * intersections + pieces + (2 * n) ** 2
assert (edges, pieces, intersections, j) == (5408, 1177, 1326, 4051)
k = 8 * max(bits, (2 * n - 1).bit_length() + 2) + 3
q = edges * (4 * k + 2) + 2
assert q == 2844610 and q > max(6 * k + 45 * bits + 32, 3 * k + 3)
words = (2 * q + 1 + 63) // 64 + 2
assert words == 88897
capacity = 4 * words
gcd = 6 * (words + 1) + 5 * capacity
scratch = max(gcd, 2 * capacity, 5 * words)
terms = (2 * j * capacity, 32 * capacity, scratch, words)
print("retained, temporary, arithmetic, resize (bytes)", [8 * x for x in terms])
total = 8 * sum(terms)
assert total == 23158024136
limit = 64 * 1024**2
assert total > limit and 32 * capacity * 8 > limit
assert 60621116 + min(8802831, 8858519, 8576921) > limit
print("estimate / limit", total / limit)

# R13. Four rational components per quadrature point, two endpoints per pair.
rank = 109
size = 101232
entries = comb(rank + 1, 2)
held = 4 * size + 2 * entries
live = held + 256 + 64 + 17
borrowed = (2 * live + 1) * 16384 * 8
assert (entries, held, live, borrowed) == (5995, 416918, 417255, 109381025792)
extra = 8 * (6 * 16384 + max(6 * 4097 + 5 * 16384, 2 * 16384, 5 * 4096) + 4096)
assert borrowed + extra == 109382697008
print("Gram admission (bytes)", borrowed, extra, borrowed + extra)
