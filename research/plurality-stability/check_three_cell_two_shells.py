"""Directed lower bound for every radial step on [.9025,.95]."""

from fractions import Fraction as Q
from math import comb

import numpy as np
from flint import arb, ctx

from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import row_endpoint, width_coefficients

N = 200
UNIT = 10**9
L, H = Q(".9025"), Q(".95")


def floor_nonnegative(u):
    # All callers have separately established nonnegativity.
    if u.contains(0):
        return 0
    assert u > 0
    return int((u * UNIT).lower().floor().unique_fmpz())


def weights(r):
    x = enclose(r)
    w = [1 - x * x, (1 - x * x) * x * arb.pi() / 2]
    for j in range(2, N + 1):
        w.append(w[j - 2] * x * x * j / (j - 1))
    return w


def gamma(x):
    return [(-x).exp()] + gamma_survival(x, N)


def rate_grid():
    rates = [L + (H - L) * j / 760 for j in range(761)]
    w = np.array([[floor_nonnegative(z) for z in weights(r)] for r in rates], np.int64)
    w = np.minimum(w[1:], w[:-1])
    ds = np.array([int((1 - r * r) * UNIT) for r in rates], np.int64)
    assert w.min() >= 0 and w.max() < UNIT and w.sum(1).max() < 10 * UNIT
    assert 0 < ds.min() and ds.max() < UNIT // 5
    return w, ds


def gamma_grid():
    radial = [enclose(Q(comb(i, i // 2), 2**i)) if i % 2 == 0 else arb(0) for i in range(N + 1)]
    angular = [arb(0)] + [v / arb.pi() ** 2 for v in width_coefficients()]
    assert len(angular) == len(radial) == N + 1
    xs = [arb(26000) ** (arb(i) / 5000) / 500 for i in range(5001)]
    lower = np.array([floor_nonnegative(x) // 10 for x in xs], np.int64)
    assert all(enclose(Q(int(v) + 2, 10**8)) > x for x, v in zip(xs, lower, strict=True))
    assert 0 < lower.min() and lower.max() < 6 * UNIT
    coeff = []
    left = gamma(xs[0])
    for x in xs[1:]:
        right = gamma(x)
        line = [[], [], [], []]
        for j, (a, b) in enumerate(zip(radial, angular, strict=True)):
            u, v = 1 - left[j], right[j]
            for out, y in zip(line, [a * u * v, b * u * u, b * v * v, 2 * b * u * v], strict=True):
                out.append(floor_nonnegative(y))
        coeff.append(line)
        left = right
    out = np.array(coeff, dtype=np.int64)
    assert out.min() >= 0 and out.max() < UNIT // 2
    return out, lower


def exponentials():
    # Table for exp(-t), t in units of 10^-7. Include an upper enclosure.
    def table(n):
        low, high = [], []
        for j in range(10000):
            v = (-arb(j) / n).exp()
            low.append(floor_nonnegative(v))
            high.append(int((v * UNIT).upper().ceil().unique_fmpz()))
        return np.array(low, np.int64), np.array(high, np.int64)

    return table(1000), table(10**7)


def middle():
    w, ds = rate_grid()
    coeff, x = gamma_grid()
    (l1, h1), (l2, h2) = exponentials()
    # All products are nonnegative. Before dividing by UNIT, each dot
    # product is <= 10 UNIT * (UNIT/2), below signed 64-bit overflow.
    for i in range(0, len(w), 40):
        y = w[i : i + 40] @ coeff.reshape(-1, N + 1).T
        a, b, c, f = (y.reshape(-1, len(x) - 1, 4) // UNIT).transpose(2, 0, 1)
        assert max(a.max(), b.max(), c.max(), f.max()) < UNIT
        lo = ds[i + 1 : i + 41, None] * x[None, :-1] // 10**10
        hi = (ds[i : i + 40, None] + 1) * (x[None, 1:] + 2) // 10**10 + 1
        assert lo.min() >= 0 and hi.max() < 10**8
        mask = (lo < 50000000) & (hi > 5000)
        p = UNIT - (h1[lo // 10000] * h2[lo % 10000] + UNIT - 1) // UNIT
        q = l1[hi // 10000] * l2[hi % 10000] // UNIT
        assert p.min() > 0 and q.min() > 0
        # p and q are simultaneous lower bounds. Complement them for uppers.
        lower = a + b * (q * q // UNIT) // UNIT + c * (p * p // UNIT) // UNIT
        lower += f * (np.maximum(p, q) ** 2 // UNIT) // UNIT
        upper = ((UNIT - q) * (UNIT - p) + UNIT - 1) // UNIT
        assert np.all((1000 * lower > 1003 * upper)[mask])


def extremes():
    a = enclose(L**2 / (1 - L**2))
    t = arb(1) / 2000
    assert 5 * a > 21
    assert row_endpoint(arb(21), width_coefficients()) > enclose(Q(".88"))
    assert (1 - (-arb(5)).exp()) > enclose(Q(".99"))
    assert enclose(H**4) + enclose((1 - L**2) * H**2) * 25 / (arb(5).exp() - 1) < enclose(Q(".86"))
    assert t.exp() / enclose(1 - H**2) < 11
    assert 3 * a.sqrt() * (-a * t).exp() / (2 * arb.pi() ** (arb(3) / 2)) > arb(1) / 2
    assert (-2 * t).exp() > enclose(Q(".99"))
    assert enclose(Q(".33")) - 11 * t.sqrt() > enclose(Q(".08"))
    assert enclose(Q(".08")) * t.sqrt() > enclose(Q(".0015"))
    assert 3 * (2 + Q(".0002")) * Q(".0002") < Q(".0015")


def obstruction():
    """Compare the two upper bounds at the 48-shell fixture, at .92."""
    from flint import arb_mat

    import check_three_cell_aligned_pair_midpoint as mp

    edges, widths = mp.fixture()
    assert len(widths) == 48 and mp.HEAD == 240
    r = Q(".92")
    scale = 1 - enclose(r) ** 2
    masses = mp.gamma_masses(edges, scale)
    squared = [sum((x - Q(1, 3)) ** 2 for x in p) for p in widths]
    z = masses * arb_mat([[enclose(x - Q(1, 3)) for x in p] for p in widths])
    second = masses * arb_mat([[enclose(b)] for b in squared])
    large = masses * arb_mat([[enclose(max(a, b)) for b in squared] for a in squared])
    sines = masses * mp.harmonic_table(widths, True)
    weights_r = [scale, scale * enclose(r) * arb.pi() / 2]
    for j in range(2, mp.HEAD + 1):
        weights_r.append(weights_r[j - 2] * enclose(r * r) * j / (j - 1))
    old, new, exact = arb(0), arb(0), arb(0)
    for j, w in enumerate(weights_r):
        u = sum(z[j, i] ** 2 for i in range(3))
        v = second[j, 0]
        mx = sum(large[j, i] * masses[j, i] for i in range(len(widths)))
        a, s, h, angular = arb(0), arb(0), arb(0), arb(0)
        for m, c in mp.cosine_weights(j):
            if m == 0:
                a = enclose(c)
                continue
            g = enclose(c) / (arb.pi() * m) ** 2
            if m % 2:
                h += 2 * g
            if m % 3:
                s += 9 * g / 4
            angular += g * sum(sines[j, 3 * (m - 1) + i] ** 2 for i in range(3))
        base = a * u - (4 * h - 3 * s) * (v - u)
        old += w * (base - 6 * (s - h) * v)
        new += w * (base - 6 * (s - h) * mx)
        exact += w * (a * u + angular - s)
    # Bound a coefficient by 40 and sum (1-r^2)(n+1)r^n.
    n = mp.HEAD + 1
    tail = enclose(40 * (1 - r * r) * r**n * ((n + 1) - n * r) / (1 - r) ** 2)
    assert old - tail > enclose(Q(".020"))
    assert new - tail > enclose(Q(".0079")) and new + tail < enclose(Q(".0082"))
    assert exact + tail < enclose(Q("-.010"))
    print("48-shell example", float(old), float(new), float(exact), float(tail))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    extremes()
    middle()
    print("Verified both tails and 760 x 5000 step panels")
    obstruction()
