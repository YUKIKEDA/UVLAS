"""Counterexamples for the design. Bounds here apply only to the test polynomials."""

import numpy as np
from numpy.polynomial.legendre import leggauss


def main():
    # A Q2 map can turn over between the last quadrature point and the face.
    def determinant(xi):
        return 1 - 1.05 * xi

    if min(determinant(leggauss(5)[0])) <= 0 or determinant(1) >= 0:
        raise ArithmeticError("inversion counterexample")

    # Equal endpoint signs do not guarantee stability inside a speed bracket.
    def sigma(u):
        return 1 - (u - 7.5) ** 2

    if not (sigma(5) < 0 and sigma(10) < 0 and sigma(7.5) > 0):
        raise ArithmeticError("missed island")

    # Constant advection still transports the delayed shedding point displacement.
    z = np.exp(0.3j)
    ages = np.arange(1, 5)
    shift = np.diag(np.ones(3), -1)
    state = np.linalg.solve(z * np.eye(4) - shift, np.eye(4)[:, 0])
    np.testing.assert_allclose(state, z**-ages, rtol=1e-14, atol=1e-15)

    # Velocity from four point vortices at (j,epsilon_j), measured at (0,1).
    def horizontal(eps):
        return -np.sum((1 - eps) / (ages**2 + (1 - eps) ** 2)) / (2 * np.pi)

    slope = (ages**2 - 1) / (2 * np.pi * (ages**2 + 1) ** 2)
    delta = 1e-5
    for direction in (state.real, state.imag):
        fd = (horizontal(delta * direction) - horizontal(-delta * direction)) / (2 * delta)
        np.testing.assert_allclose(fd, slope @ direction, rtol=1e-8, atol=1e-11)
        if abs(fd) < 1e-4:
            raise ArithmeticError("missing position history")
    print("inversion, island and delayed position controls passed")


if __name__ == "__main__":
    main()
