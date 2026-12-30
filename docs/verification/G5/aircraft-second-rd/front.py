"""Integer elimination with the shorter column kept at a shared pivot."""

import sys

from interface import cancel


def run():
    bank = {}
    retired = 0
    count = int(sys.argv[1]) * 6 if len(sys.argv) > 1 else 0
    end = count + 30 if count else 49
    for line in sys.stdin:
        if line.startswith("panel"):
            idx = int(line.split()[1])
            assert idx == count
            print(idx, retired + len(bank), sep=",", flush=True)
            count += 1
            prior = len(bank)
            bank = {k: v for k, v in bank.items() if k >= 16384 + 2048 * count}
            retired += prior - len(bank)
            continue
        words = iter(map(int, line.split()))
        x = dict(zip(words, words, strict=True))
        while x:
            k = min(x)
            if k not in bank:
                bank[k] = x
                break
            if len(x) < len(bank[k]):
                bank[k], x = x, bank[k]
            x = cancel(x, bank[k], k)
    assert count == end


if __name__ == "__main__":
    run()
