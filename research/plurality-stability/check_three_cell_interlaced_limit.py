"""Directed three-mode obstruction to separate signed angular tests."""

import json
from fractions import Fraction as Q
from math import comb
from pathlib import Path

from flint import arb, ctx

from check_three_cell_disk_polynomial import COEFFICIENTS, SCALE
from check_three_cell_interlaced_probes import EVEN, ODD
from check_three_cell_radial_angular_prices import enclose


def c(x):
    return enclose(Q(x))


def main():
    ctx.prec = 256
    pi = arb.pi()
    T1, T2 = 9 / (8 * pi), 9 / (16 * pi**2)
    a, d = c(".9025"), c(".92")
    q, E = c(".006"), c(".008")
    v = [arb(1), arb(1) / 2, arb(1) / 4]
    g = [q * x * x for x in v] + [arb(0)] * 157
    mass = sum(g)
    assert mass < E
    # A balanced polynomial extension for testing the two Gram lower bounds only.
    # L1 + L2/2 + L3/4 in ascending powers.
    f = [arb(7) / 4, -arb(11) / 4, arb(5) / 8, -arb(1) / 24]
    M = sum(u * w * (arb(3) / 2 + i + j).gamma() for i, u in enumerate(f) for j, w in enumerate(f))
    data = json.loads(
        Path(__file__).with_name("three_cell_sharp_angular_diagonal.json").read_text()
    )
    (phi,) = [row["direction"] for row in data["point_rank_one"] if Q(row["rate"]) == Q(".9")]
    beta2 = q * sum(x * phi[j] * c(".9") ** (j + 1) / 2**24 for j, x in enumerate(v)) ** 2
    S = q * sum(x * COEFFICIENTS[j + 1] / SCALE for j, x in enumerate(v)) ** 2
    R = sum(t * d ** (2 * j) for j, t in enumerate(g, 1))
    odd = (ODD[0] * v[0] + ODD[1] * v[2]) / 1000
    even = EVEN[0] * v[1] / 1000
    cap = q * (2 * odd * even - c(".2") * (odd**2 + even**2)) - c(".004") * mass - c(".0003") * E
    assert mass - c("1.07") * g[0] - c(".0003") * E > 0
    assert 16 * mass - c("16.002") * (g[0] + g[1]) - c(".0003") * E > 0

    U = [arb(0)] * 321
    for j in range(160):
        U[1 + 2 * j] = c(".3558") * (arb(comb(2 * j, j)) / 4**j) ** 2 / (j + 1)
        U[2 + 2 * j] = c(".020") / comb(j + 2, 2) + g[j]
    U[3] += c(".054321")
    U[12] += c(".055377")
    D = T1 - U[1]
    assert sum(U) < arb(2) / 3 and min(U[1:]) > 0
    assert U[1] > c(".247") and U[2] < c(".167") and U[1] + c(".34") * U[2] > c(".304")
    assert U[2] - T2 < c(".98") * D and U[2] - T2 < g[0]
    assert c(".269") * E < D and c("1.68e-7") < D < 8 * E
    assert D > 3 * q * M / (2 * pi ** (arb(3) / 2))
    assert S > c(".01176") * E and g[0] < 2 * E and beta2 > c("1e-6")
    assert U[5] > 3 * (U[1].sqrt() - c(".9") * T1.sqrt()) ** 2

    def F(x):
        return sum(y * x**j for j, y in enumerate(U))

    def T(x):
        return 3 * ((-x).acos() ** 2 - (x / 2).acos() ** 2) / (4 * pi**2)

    assert F(a) - T(a) < -c(".0015") * beta2
    for j in range(71, 100):
        x = arb(j) / 100
        assert 2 * F(x) - F(2 * x * x - 1) < arb(2) / 3
    gain = F(d) - T(d)
    assert gain > c(".000599") and gain < cap and gain < R - c(".499") * E
    assert gain < S / c(".24") - c(".049") * E
    error = arb(2) / (3 * (1 - d)) * (d**320 + ((d - a) / (1 - a)) ** 17)
    assert gain / (d * (1 - d)) - error > c(".0081")
    loss = T2 - U[2] + g[0]
    bound = arb(3).sqrt() / 2 * (arb(12).sqrt() * D / c(".269") + arb(26) / 3 * (-arb(12)).exp())
    assert loss > c(".036") and bound < c(".026")
    print("gain, cap, second loss, shared upper", *map(float, (gain, cap, loss, bound)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
