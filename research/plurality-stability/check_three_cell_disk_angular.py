"""Directed angular and radial checks for the disk polynomial comparison."""

from fractions import Fraction as Q

from flint import arb, arb_mat, ctx

import check_three_cell_aligned_pair_midpoint as mp
from check_three_cell_disk_polynomial import COEFFICIENTS, SCALE
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import row_endpoint, width_coefficients


def radial():
    a, d = Q(".9025"), Q(".92")
    alpha = a * a / (1 - a * a)
    coef = width_coefficients()
    assert (
        coef[0] * (-arb(1) / 20).exp() * enclose(alpha).sqrt() / arb.pi() ** (arb(3) / 2)
        > arb(1) / 2
    )
    for i in range(5, 440):
        assert (
            row_endpoint(arb(i) / 100, coef) > enclose(min(Q(1), Q(i + 1, 100) / alpha)).sqrt() / 2
        ), i
    assert 2 * d**322 / (1 - d * d) < Q(".001")
    small = [
        j
        for j, c in enumerate(COEFFICIENTS)
        if j and Q(c, SCALE) ** 2 < Q(".000292") * d ** (2 * j)
    ]
    assert small == [14, 47], small
    assert Q(".000292") * (Q(".499") - 2 * sum(d ** (2 * j) for j in small)) > Q(".000088")
    assert arb(3) / (2 * arb.pi() ** (arb(3) / 2)) > enclose(Q(".269"))
    assert (3 * arb.pi()).sqrt() / 2 < enclose(Q("1.54"))
    assert enclose(Q("1.54")) * 2 * 26 * (-arb(25)).exp() / 15 < enclose(Q("1e-9"))


def formal(include_fifth):
    # A relaxation point. No claim of realization by arcs.
    entries = (
        [355090, 59892, 69656, 11000, 23648, 86784]
        if include_fifth
        else [355130, 59893, 74689, 0, 61852, 54349]
    )
    U = {j: arb(c) / 10**6 for j, c in zip([1, 2, 3, 5, 11, 12], entries, strict=True)}
    E = arb(11) / 1000
    g = arb(107) / 10000
    signed = g * (arb(COEFFICIENTS[1]) / SCALE) ** 2
    a, d = arb(361) / 400, arb(23) / 25
    pi = arb.pi()
    T1, T2 = 9 / (8 * pi), 9 / (16 * pi**2)
    D = T1 - U[1]

    def F(x):
        return sum(y * x**j for j, y in U.items())

    def T(x):
        return 3 * ((-x).acos() ** 2 - (x / 2).acos() ** 2) / (4 * pi**2)

    def c(s):
        return enclose(Q(s))

    assert 0 < g < E and g < U[2] and F(arb(1)) < arb(2) / 3
    assert U[1] > c(".247") and U[2] < c(".167") and U[1] + c(".34") * U[2] > c(".304")
    assert U[2] - T2 < g and U[2] - T2 < c(".98") * D
    assert D > c("1.68e-7") and c(".269") * E < D and D < 8 * E
    assert F(a) - T(a) < -c("1.5e-9")
    for j in range(71, 100):
        v = arb(j) / 100
        assert 2 * F(v) - F(2 * v * v - 1) < arb(2) / 3
    gain = F(d) - T(d)
    # Check the fifth-degree obstruction and its limitation.
    survival = mp.gamma_survival(arb(6), 5)
    absolute = arb(7) / 8 + 2 * (arb(5) / 8 * survival[4] - arb(3) / 2 * survival[2])
    assert absolute < c(".9") and U[1].sqrt() > c(".9") * T1.sqrt()
    required = 3 * (U[1].sqrt() - c(".9") * T1.sqrt()) ** 2
    if include_fifth:
        assert U[5] > required
    else:
        assert U[5].is_zero() and required > c(".008")
    assert gain > c(".00093" if include_fifth else ".00098")
    assert gain < d * d * g - c(".499") * E
    assert signed > c(".01176") * E and gain < signed / c(".24") - c(".049") * E
    error = arb(2) / (3 * (1 - d)) * (d**320 + ((d - a) / (1 - a)) ** 17)
    assert gain / (d * (1 - d)) - error > c(".0126" if include_fifth else ".0133")
    print("formal gain and row lower bound", float(gain), float(gain / (d * (1 - d)) - error))


def angular():
    edges, widths = mp.fixture()
    assert len(widths) == 48 and edges[4] == Q(11, 12) and edges[15] == Q(11, 16)
    r = enclose(Q(".92"))
    scale = 1 - r * r
    masses = mp.gamma_masses(edges, scale)
    mean = masses * arb_mat([[enclose(x - Q(1, 3)) for x in p] for p in widths])
    table = mp.harmonic_table(widths, True)
    N = mp.HEAD
    squares = masses * arb_mat(
        [[sum(table[i, 3 * m + k] ** 2 for k in range(3)) for m in range(N)] for i in range(48)]
    )
    g = arb_mat(
        [
            [arb(int(i < 15) * a - int(i < 4) * b) / 5 for a, b in [(1, 4), (-1, 3), (-1, 3)]]
            for i in range(48)
        ]
    )
    residual = arb_mat([[2 * table[i, k] - g[i, k] for k in range(3)] for i in range(48)])
    moment = masses * arb_mat(
        [[sum(g[i, k] * residual[i, k] for k in range(3))] for i in range(48)]
    )
    u, v = masses * g, masses * residual
    weight = [scale, scale * r * arb.pi() / 2]
    base, price = arb(0), arb(0)
    for n in range(N + 1):
        if n >= 2:
            weight.append(weight[n - 2] * r * r * n / (n - 1))
        for m, q in mp.cosine_weights(n):
            c = weight[n] * enclose(q)
            if not m:
                base += c * sum(mean[n, k] ** 2 for k in range(3))
                continue
            c /= (m * arb.pi()) ** 2
            base += c * (squares[n, m - 1] - (arb(9) / 4 if m % 3 else 0))
            if m == 1:
                price += c * (moment[n, 0] - sum(u[n, k] * v[n, k] for k in range(3)))
    tail = 4 * scale * r ** (N + 1) * ((N + 2) - (N + 1) * r) / (1 - r) ** 2
    print("base, price, tail, upper", *map(float, (base, price, tail, base - price + tail)))
    assert base + tail < enclose(Q(".009060"))
    assert price > enclose(Q(".00918"))
    assert base - price + tail < -enclose(Q(".000120"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 256
    radial()
    formal(False)
    formal(True)
    angular()
