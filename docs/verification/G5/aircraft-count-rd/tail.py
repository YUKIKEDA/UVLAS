"""Use the same whole-thickness polynomial trace test for the detached tail."""

from pathlib import Path


def generate():
    raw = Path("../spar-global-rd/assembled.cpp").read_text()
    for old, new in (
        (
            "length(3, 40), c = Q(2, 5) - i * length / 6",
            "length(1, 14), c = Q(4, 25) - i * length * Q(12,125)",
        ),
        ("r = Q(j, 24)", "r = Q(3*j,125)"),
        ("0x1.74b49cf3902d4p-2", "0x1.665a8349d55e1p-4"),
        ("Q(1, 25) + (-r * (c - 2 * a) - a / 6)", "(-r * (c - 2 * a) - a * Q(12,125))"),
        ("Q(1, 6)", "Q(12,125)"),
        (" / 5;", " / 10;"),
        ("shrink(1, 32 - i)", "shrink(3, 70 - 3*i)"),
        ("i < 15", "i < 6"),
        ("index < 64", "index < 28"),
    ):
        if old not in raw:
            raise ValueError(old)
        raw = raw.replace(old, new)
    return raw


if __name__ == "__main__":
    print(generate())
