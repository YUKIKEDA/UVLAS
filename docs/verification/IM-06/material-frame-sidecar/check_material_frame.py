"""Compare the two analytical rotations with projections of the Case axes."""


def rotate(matrix, axis):
    return tuple(sum(a * b for a, b in zip(row, axis, strict=True)) for row in matrix)


def main():
    rotations = {
        0: ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
        90: ((0, -1, 0), (1, 0, 0), (0, 0, 1)),
    }
    for layer, angle, axis, expected in (
        (1, 60, (0, 1, 2), True),
        (2, -30, (1, 0, 1), True),
        (2, -30, (0, 1, 2), False),
    ):
        degrees = 30 + angle
        reference = rotate(rotations[degrees], (1, 0, 0))
        projected = (axis[0], axis[1], 0)
        if (reference == projected) != expected:
            raise ValueError((layer, reference, projected))
        print(layer, degrees, reference, projected, expected)


if __name__ == "__main__":
    main()
