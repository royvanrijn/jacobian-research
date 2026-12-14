"""Directed Hermite head and exact optimization of a formal third-harmonic redistribution."""

import json
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_disk_polynomial import COEFFICIENTS, SCALE
from check_three_cell_interlaced_probes import EVEN, ODD
from check_three_cell_radial_angular_prices import enclose

R = Q(".17")


@lru_cache(None)
def c(x):
    return enclose(Q(x))


def reference(N, order, amplitudes):
    # The two-amplitude case has an unperturbed third label.
    assert N % 2 == 0 and len(amplitudes) in (2, 3)
    assert all(abs(q) < c("1.16") for q in amplitudes)
    pi = arb.pi()
    err = (pi * N * c(R) * c("1.16")) ** order / factorial(order)
    assert err < c("1e-19")
    energy = [arb(0)] * (N + 1)
    third = {}
    for parity in (0, 1):
        # powers t^(i+parity/2)
        modes = range(2 - parity, N + 1, 2)
        n = N // 2 + 1 - parity
        table = []
        for k in range(order):
            rate = 4 * k + 1
            q = (pi / rate).sqrt() / rate / 2 if parity else arb(1) / rate
            row = [q]
            for i in range(1, n):
                row.append(row[-1] * (2 * i + parity) / (2 * rate))
            table.append(row)
        weights = []
        for m in modes:
            a = m * pi * c(R)
            for sign in amplitudes:
                start = m * (c("1/3") - sign * c(R) / 5)
                cyc = [start.sin_pi(), start.cos_pi()]
                cyc += [-x for x in cyc]
                term = arb(1)
                coeff = []
                for k in range(order):
                    coeff.append(cyc[k % 4] * term)
                    term *= a * sign / (k + 1)
                weights.append(coeff)
        # Each column integrates the Taylor sums against the indicated power of t.
        moments = (arb_mat(weights) * arb_mat(table)).tolist()
        for i, m in enumerate(modes):
            h = m // 2
            C = [(arb(1) + arb(m) / 2).gamma()]
            for j in range(1, (N - m) // 2 + 1):
                C.append(C[-1] * (m + 2 * j - 2) / (2 * j))
            for j, mean in enumerate(C):
                # Expand the associated Laguerre polynomial, then normalize.
                row = [arb((-1) ** k * comb(j + m, j - k)) / factorial(k) for k in range(j + 1)]
                norm = arb(factorial(j)) / factorial(m + j)
                vals = [
                    sum(b * y for b, y in zip(row, f[h : h + j + 1]))
                    for f in moments[len(amplitudes) * i : len(amplitudes) * (i + 1)]
                ]
                if len(amplitudes) == 2:
                    vals += [mean * (arb(m) / 3).sin_pi()]
                e = (
                    2
                    / (pi * m) ** 2
                    * sum(u * u for u in (x * norm.sqrt() + arb(0, err) for x in vals))
                )
                assert e.rad() < c("1e-15"), (m, j, e)
                energy[m + 2 * j] += e
                if m == 3:
                    third[m + 2 * j] = e
    return energy, third


def tripod(x):
    return 3 * ((-x).acos() ** 2 - (x / 2).acos() ** 2) / (4 * arb.pi() ** 2)


def curve(U, x):
    return sum(u * x**j for j, u in enumerate(U))


def weightedE():
    def L(t):
        return arb.pi().sqrt() * arb(t).sqrt().erf() / (2 * t * arb(t).sqrt())

    return 2 * c(R) ** 2 * (L(9) - 2 * L(5) / 5 + L(1) / 25)


def radial(N):
    return [c(R) / 5 * c(".8") ** j for j in range(1, N // 2 + 1)]


def head(Y):
    U = Y[:]
    for j, x in enumerate(radial(len(Y) - 1), 1):
        U[2 * j] += 2 * x * x
    return U


def check_prices(F, gain):
    pi = arb.pi()
    T1, T2 = 9 / (8 * pi), 9 / (16 * pi**2)
    D = T1 - F[1]
    E = weightedE()
    v = radial(320)
    g = [2 * x * x for x in v]
    assert max(g) < 2 * E
    assert D > c(".269") * E and D > c("1.68e-7") and D < 8 * E
    assert F[1] > c(".247") and F[2] < c(".167") and F[1] + c(".34") * F[2] > c(".304")
    assert F[2] - T2 < c(".98") * D and F[2] - T2 < g[0]
    assert F[5] > 3 * (F[1].sqrt() - c(".9") * T1.sqrt()) ** 2
    data = json.loads(
        Path(__file__).with_name("three_cell_sharp_angular_diagonal.json").read_text()
    )
    (phi,) = [row["direction"] for row in data["point_rank_one"] if Q(row["rate"]) == Q(".9")]
    beta2 = 2 * sum(x * phi[j] * c(".9") ** (j + 1) / 2**24 for j, x in enumerate(v[:48])) ** 2
    assert c(".0016") < beta2 < c(".0023")
    assert curve(F, c(".9025")) - tripod(c(".9025")) < -c(".0015") * beta2
    S = 2 * sum(x * COEFFICIENTS[j + 1] / SCALE for j, x in enumerate(v)) ** 2
    cost = sum(x * c(".92") ** (2 * j) for j, x in enumerate(g, 1))
    odd = sum(x * y for x, y in zip(ODD, v[:54:2], strict=True)) / 1000
    even = sum(x * y for x, y in zip(EVEN, v[1:54:2], strict=True)) / 1000
    mass = sum(g[:54])
    assert gain < S / c(".24") - c(".049") * E
    assert gain < cost - c(".499") * E
    assert (
        gain
        < 2 * (2 * odd * even - c(".2") * (odd * odd + even * even))
        - c(".004") * mass
        - c(".0003") * E
    )
    assert gain < mass - c("1.07") * g[0] - c(".0003") * E
    assert gain < 16 * mass - c("16.002") * (g[0] + g[1]) - c(".0003") * E
    for i in range(71, 100):
        x = arb(i) / 100
        assert 2 * curve(F, x) - curve(F, 2 * x * x - 1) < arb(2) / 3 - c(".0004")


def main():
    ctx.prec = 1024
    Y, W = reference(320, 640, [1, -1])
    U = head(Y)
    a, d = c(".9025"), c(".92")
    F = U[:]
    mass = arb(0)
    for n, x in W.items():
        if n >= 11:
            F[n] -= x
            mass += x
    y = (tripod(a) - c(".00008") - curve(F, a)) / mass
    theta = (y - a**13) / (a**11 - a**13)
    assert c(".199") < theta < c(".200") and c(".00419") < mass < c(".00420")
    F[11] += mass * theta
    F[13] += mass * (1 - theta)
    assert min(F[1:]) > 0 and sum(F) < arb(2) / 3
    assert curve(F, c(".90365")) - tripod(c(".90365")) < -c(".000061")
    gain = curve(F, d) - tripod(d)
    assert c(".000215") < gain < c(".000216")
    actual = curve(U, d) - tripod(d)
    assert actual + 2 * d**321 / 3 < -c(".00114")
    assert F[13] > c(".00735") and U[13] < c(".00401")
    error = arb(2) / (3 * (1 - d)) * (d**320 + ((d - a) / (1 - a)) ** 17)
    J = gain / (d * (1 - d))
    assert J - error > c(".00293") and J + error < c(".00294")
    check_prices(F, gain)
    print(
        "mass, theta, actual and formal head gains, normalized endpoint",
        *map(float, (mass, theta, actual, gain, J)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
