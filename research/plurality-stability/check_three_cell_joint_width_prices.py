"""Directed check of the conditional balance dual for all widths on equal-mass panels."""

import json
from fractions import Fraction
from itertools import combinations, pairwise
from math import comb
from pathlib import Path

from flint import arb, arb_mat, ctx

import check_three_cell_conditioned_pair_widths as panels

PAYLOAD = Path(__file__).with_name("three_cell_joint_width_prices.json")
N, M = 480, 96


def q(x):
    v = Fraction(x)
    return arb(v.numerator) / v.denominator


def grid(data):
    low = q("1e-7")
    a = q("1/3")
    z = [-a * (low / a) ** (arb(j) / 176) for j in range(177)]
    z += [arb(0)] + [low * (2 * a / low) ** (arb(j) / 176) for j in range(177)]
    for x, y in pairwise(z):
        if not x.is_zero() and not y.is_zero():
            assert (x - y) ** 2 < q(".008") * x * y
    s = data["knots"]
    assert s[0] == 0 and s[-1] == 176 and s == sorted(set(s))
    knots = s + [354 - j for j in reversed(s)]

    def lift(row):
        assert len(row) == len(knots)
        out = [arb(0)] * len(z)
        v = [arb(x) / data["scale"] for x in row]
        for n, (i, j) in enumerate(pairwise(knots)):
            if i == 176:
                continue
            for k in range(i, j + 1):
                out[k] = v[n] + (v[n + 1] - v[n]) * (z[k] - z[i]) / (z[j] - z[i])
        return out

    return z, lift


def tail_check():
    r = q(".92")
    tail = r ** (N + 1) * (N + 2 - (N + 1) * r) / (1 - r) ** 2
    for n in range(M + 1, N + 1):
        mass = 2 * sum(comb(n, k) for k in range((n - M - 1) // 2 + 1))
        tail += (n + 1) * r**n * mass / 2**n
    assert 24 * tail < q("1e-10")
    # SH2 weighted truncation, using |C_j| <= 10 j V.
    a = q(".9025")
    u = (r - a) / (1 - a)
    err = 10 * (
        r**320 * (321 - 320 * r) / (1 - r) ** 2
        + u**17 * (18 - 17 * u) / ((1 - a) ** 2 * (1 - u) ** 2)
    )
    assert err < q(".000001")
    assert (-q(".007") + err) / (r * (1 - r)) + q(".00014") * 3 < -q(".09")
    assert q(".007") < q(".0279") - 11 * q(".00002") - 10 * q(".002") - 10 * 3 * q(
        "1e-14"
    ) / 4 * 12 / q(".0002") ** 2 - q("1e-10")


def verify(data, L, rate=".92", gap=".0279", slope="1.51", third=250):
    assert L in (4, 8, 12)
    z, lift = grid(data)
    pairs = list(combinations(range(L), 2))
    size = len(z)
    count = len(pairs)
    rows = list(map(lift, data[str(L)]))
    assert len(rows) == L**2
    prices = [[a * x * x for a, x in zip(row, z)] for row in rows[: 2 * count]]
    lam = [[a * x for a, x in zip(row, z)] for row in rows[2 * count :]]
    for row in lam:
        for i in range(size - 1):
            assert row[i + 1] - row[i] < q(slope) * (z[i + 1] - z[i])
    save = panels.PANELS, panels.DEGREE, panels.HARMONIC
    try:
        panels.PANELS, panels.DEGREE, panels.HARMONIC = L, N, M
        head, _ = panels.radial_tables(q(rate))
    finally:
        panels.PANELS, panels.DEGREE, panels.HARMONIC = save
    # m=0 uses centered widths, all other modes use unnormalized sines.
    S = [arb(0)] + [(arb(m) / 3).sin_pi() for m in range(1, M + 1)]
    D = [arb(1)] + [m * arb.pi() * (arb(m) / 3).cos_pi() for m in range(1, M + 1)]
    F = [z] + [
        [(arb(m) * (x + q("1/3"))).sin_pi() - S[m] for x in z] for m in range(1, M + 1)
    ]
    G = arb_mat(F)
    K = [h.tolist() for h in head]
    R = [[sum(row) for row in k] for k in K]
    A = arb_mat(
        [
            [sum(K[m][i][j] * D[m] ** 2 for m in range(M + 1)) for j in range(L)]
            for i in range(L)
        ]
    )
    for i in range(L):
        A[i, i] -= sum(R[m][i] * (S[m] * m * arb.pi()) ** 2 for m in range(1, M + 1))
        assert L * sum(R[m][i] * (m * arb.pi()) ** 3 for m in range(1, M + 1)) < third
    P = arb_mat(
        [[int(i == j) - int(i == L - 1) for j in range(L - 1)] for i in range(L)]
    )
    ident = arb_mat([[int(i == j) for j in range(L)] for i in range(L)])
    test = (P.transpose() * (-L * A - q(".2") * ident) * P).tolist()
    for i, row in enumerate(test):
        assert row[i] > 0
        for j in range(i + 1, L - 1):
            for k in range(i + 1, L - 1):
                test[j][k] -= test[j][i] * row[k] / row[i]
    for i in range(L):
        unary = [
            prices[n + (count if b == i else 0)]
            for n, (a, b) in enumerate(pairs)
            if i in (a, b)
        ]
        for t, x in enumerate(z):
            if x.is_zero():
                continue
            val = L * sum(
                K[m][i][i] * F[m][t] * F[m][t]
                + 2 * R[m][i] * S[m] * (F[m][t] - D[m] * x)
                for m in range(M + 1)
            )
            assert (
                val + sum(row[t] for row in unary) - lam[i][t] * x < -q(gap) * x * x
            ), (i, t)
    # Check every signed pair cost, including zero on just one side.
    fee = [q(".00002") * x * x for x in z]
    for n, (i, j) in enumerate(pairs):
        H = arb_mat([[2 * L * K[m][i][j] * a for a in row] for m, row in enumerate(F)])
        cross = G.transpose() * H
        left, right = prices[n], prices[n + count]
        for t, x in enumerate(z):
            v = left[t] + fee[t]
            for u, y in enumerate(z):
                if t == 177 and u == 177:
                    continue
                assert (
                    cross[t, u] < v + right[u] + fee[u] + lam[i][t] * y + lam[j][u] * x
                ), (i, j, t, u)
    print(L, "annuli,", len(pairs) * size**2, "pair entries checked", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 120
    tail_check()
    data = json.loads(PAYLOAD.read_text())
    for L in (8, 12):
        verify(data, L)
