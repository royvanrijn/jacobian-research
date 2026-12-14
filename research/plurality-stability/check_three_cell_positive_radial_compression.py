"""Directed constants for positive radial compression and the 48-shell benchmark."""

from fractions import Fraction
from itertools import pairwise
from math import comb

from flint import arb, arb_mat, ctx

import check_three_cell_aligned_pair_midpoint as shells


def q(s):
    return shells.enclose(Fraction(s))


def mesh(edges, top, T, R, near, far, expected):
    low, d, a, H = q(".9025"), q(top), q("1e-14"), q("1/2")
    g = 1 - d * d
    b = d / g
    alpha = (1 - d) / (1 + d)
    C = ((arb.pi() / alpha).sqrt() + 1 / alpha) / g
    end = (2 * a + (-alpha * T * T).exp() / alpha) / g
    trim = q("2.012") * (C * end).sqrt()
    assert trim < q(".0003")
    points = [a] + [arb(2) ** (-j) for j in range(2, 47)]
    points += [arb(i) / 2 for i in range(1, 2 * T + 1)]
    points += [(-shells.enclose(e).log()).sqrt() for e in edges[1:-1]]
    points.sort(key=float)
    nodes = 1
    max_count = 0
    for x, y in pairwise(points):
        h = y - x
        assert h > 0 and (h < H or (h - H).is_zero())
        close = x < R
        assert close or x >= R
        beta = near if close else far
        L = (
            (beta + 2 * b * (R + (1 - low) * T)) * h
            + 2 * b * h * H
            + 2 * (d * d / g - low * low / (1 - low * low)) * h * h
        )
        # The smallest such N is used, including orders 0,...,N-1.
        N = int(float(L)) + 1
        assert N > L and N - 1 < L

        def log_tail(n, h=h, L=L):
            D = (d * d / g - low * low / (1 - low * low)) * h * h
            return (
                arb(2).log()
                + 4 * b * h * H
                + n * (1 + (L / n).log())
                - L
                + D * (n / L - 1) ** 2
            )

        while not log_tail(N) < -51:
            assert log_tail(N) > -51
            N += 1
        assert beta > 2 * b * R
        if close:
            assert beta > 2 * b * R + 2 * (2 * b * N).sqrt()
        nodes += N
        max_count = max(max_count, N)
    assert nodes == expected
    dist = R - 2 * H - (1 - low) * T
    assert dist > 0
    row = (-arb(51)).exp() * (
        1 + 2 * arb.pi().sqrt() * d * T / g.sqrt()
    ) + 2 * T * T / g * (-(dist**2) / (1 - low**2)).exp()
    assert q("2.006") * row / a < q(".00001") and row < q("1e-16")
    loss = T * (q("13.5") * d + 10 / low) / g ** q("2.5") / 8 / 8000**2
    assert loss < q(".00056")
    assert q(".0003") + q(".00001") + q(".00056") + q(".001") < q(".003") - q(
        "1.006"
    ) * q(".001")
    print(
        top,
        "blocks",
        len(points) - 1,
        "nodes",
        nodes,
        "max per block",
        max_count,
        "trim",
        float(trim),
        "kernel",
        float(q("2.006") * row / a),
        "chord",
        float(loss),
    )


def polar_terms(widths, N):
    angles = arb_mat(
        len(widths),
        3 * N,
        [
            (m * shells.enclose(p)).sin_pi()
            for row in widths
            for m in range(1, N + 1)
            for p in row
        ],
    )
    z = arb_mat([[shells.enclose(p - Fraction(1, 3)) for p in row] for row in widths])
    coeff = []
    for n in range(N + 1):
        col = []
        for m in range(n % 2, n + 1, 2):
            c = arb(comb(n, (n - m) // 2)) / 2**n
            col.append((m, c * q("1.006") if not m else 2 * c / (m * arb.pi()) ** 2))
        coeff.append(col)
    return z, angles, coeff


def evaluate(rate, edges, terms):
    z, angles, coeff = terms
    d = 1 - rate**2
    N = len(coeff) - 1

    def survival(e):
        if not e:
            return [arb(0)] * (N + 1)
        t = -shells.enclose(e).log() / d
        return [(-t).exp(), *shells.gamma_survival(t, N)]

    S = list(map(survival, edges))
    masses = arb_mat(
        N + 1,
        len(S) - 1,
        [lo[n] - hi[n] for n in range(N + 1) for lo, hi in pairwise(S)],
    )
    v = (masses * z).tolist()
    sine = (masses * angles).tolist()
    inv = [d, d * rate * arb.pi() / 2]
    for n in range(2, N + 1):
        inv.append(inv[n - 2] * rate**2 * n / (n - 1))
    value = arb(0)
    for n, row in enumerate(coeff):
        block = arb(0)
        for m, c in row:
            if m:
                start = 3 * (m - 1)
                block += c * (
                    sum(x * x for x in sine[n][start : start + 3])
                    - (q("9/4") if m % 3 else 0)
                )
            else:
                block += c * sum(x * x for x in v[n])
        value += inv[n] * block
    return value + 3 * rate ** (N + 1) * (N + 2 - (N + 1) * rate) / (1 - rate) ** 2


def benchmark(edges, widths):
    terms = polar_terms(widths, 400)
    upper = []
    for j in range(20):
        r = q(".9025") + arb(j) / 400
        v = evaluate(r, edges, terms)
        upper.append(v)
        if j == 7:
            assert v < q("-.0103")
            print("48 shells, .92 upper", float(v))
    assert all(v < q("-.0077") for v in upper)
    # The tripod second derivative is at most 2/gap^2 by the binomial theorem.
    chord = 2 / q(".05") ** 2 / 8 / 400**2
    assert q("-.0077") + chord < q("-.007")
    assert q("-.007") + q(".00001") * q("2/3") + q("2.012") * (
        2 * q("1e-28") + (-(arb(26) ** 2)).exp()
    ) < q("-.0069")
    assert q("-.0069") + q("2.012") * (1 + q("1e-16")) * q(".003") < 0
    print("48 shells, worst knot upper", max(map(float, upper)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 180
    edges, widths = shells.fixture()
    mesh(edges, ".92", 26, 7, 212, 85, 15656)
    mesh(edges, ".95", 35, 8, 359, 156, 31118)
    benchmark(edges, widths)
