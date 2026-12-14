"""Directed replay of BWP1 through BWP3 with python-flint. Run with assertions enabled."""

import itertools
import json
import lzma
import sys
from math import comb, factorial
from pathlib import Path

from flint import arb as R
from flint import arb_mat, ctx

N = 9
M = 144
L = 136
T = R(7) / 2
rates = range(9025, 9201, 35)


def mesh(edges=None, *, N=N, L=L):
    if edges is None:
        edges = [R(i) / 10**6 for i in [1, 100, 4000, 60000, 220000]] + [
            R(i) / 10 for i in range(5, 36, 3)
        ]

    def basis(i, x):
        return comb(N, i) * x**i * (1 - x) ** (N - i)

    c = [(1 - (R(i) / N).cos_pi()) / 2 for i in range(N + 1)]
    inv = arb_mat([[basis(i, x) for i in range(N + 1)] for x in c]).inv()
    y = []
    tag = []
    m = [R(0) for _ in range(L)]
    for j, (l, u) in enumerate(itertools.pairwise(edges)):
        H = u - l
        # Integrals of y^n exp(-y^2)
        a, b = (-l * l).exp(), (-u * u).exp()
        I = [R.pi().sqrt() * (u.erf() - l.erf()) / 2, (a - b) / 2]
        for n in range(2, N + 2):
            I.append(((n - 1) * I[-2] + l ** (n - 1) * a - u ** (n - 1) * b) / 2)
        J = [
            2
            * sum(comb(n, k) * (-l) ** (n - k) * I[k + 1] for k in range(n + 1))
            / H**n
            for n in range(N + 1)
        ]
        for i in range(N + 1):
            m[N * j + i] += comb(N, i) * sum(
                comb(N - i, k) * (-1) ** k * J[k + i] for k in range(N - i + 1)
            )
            if i or not j:
                tag.append(l + H * i / N)
                y.append(l + H * c[i])
    assert len(y) == L and min(m) > 0
    return edges, y, tag, m, inv


def loss(edges, r, *, N=N, L=L, T=T, top_panel=10):
    g = 1 - r * r
    b = 2 / (1 + r * r)
    sig2 = g / (1 + r * r)
    x = T * T / (2 * sig2)
    ret = [R(0) for _ in range(L)]
    for i, (l, u) in enumerate(itertools.pairwise(edges)):
        lam = (b * r * u) ** 2 / (2 * sig2)
        p = (-lam).exp()
        q = (-x).exp()
        cdf = prob = R(0)
        for n in range(300):
            cdf += q
            prob += p * cdf
            p *= lam / (n + 1)
            q *= x / (n + 1)
        prob += p / (1 - lam / 301)
        debit = b * (-sig2 * l * l / 2).exp() * prob
        if i >= top_panel:  # Panels starting at 2 or above
            debit -= R(".35") * ((T - l * r) / g.sqrt()).erfc()
        for a in range(i * N, i * N + N + 1):
            ret[a] = ret[a].max(debit)
    return ret


def features(z):
    rows = [[R(1)] * (len(z) * (len(z) + 1) // 2) + [R(0)] * len(z)]
    b = R(1) / 3
    for m in range(1, M + 1):
        a = (b * m).sin_pi() / (m * R.pi())
        c = (b * m).cos_pi()
        F = [(((b + x) * m).sin_pi() / (m * R.pi()) - a) / x for x in z]
        rows.append(
            [F[i] * F[j] for i in range(len(z)) for j in range(i, len(z))]
            + [2 * a * (c - f) / x for f, x in zip(F, z)]
        )
    return arb_mat(rows)


def kernels(y, inv, r, z, *, N=N, L=L):
    # Evaluate all mixed and one-sided coefficients at the Lobatto nodes.
    feat = features(z) if z is not None else None
    g = 1 - r * r
    tab = [[None] * L for _ in y]
    for i, u in enumerate(y):
        rows = []
        for v in y[i:]:
            x = 2 * r * u * v / g
            f = 2 * (-r * r * (u * u + v * v) / g).exp() / g
            a, b = x.bessel_i(M + 1) * f, x.bessel_i(M) * f
            row = [b]
            for m in range(M, 0, -1):
                a, b = b, a + (2 * m / x) * b
                row.append(b)
            row[-1] /= 2
            rows.append(row[::-1])
        prod = (arb_mat(rows) * feat).table() if feat is not None else rows
        for j, row in enumerate(prod, i):
            tab[i][j] = tab[j][i] = row
    # Change basis along one axis and transpose, twice.
    for _ in range(2):
        out = []
        for line in tab:
            data = [line[0]]
            for a in range(0, L - 1, N):
                data.extend((inv * arb_mat(line[a : a + N + 1])).table()[1:])
            out.append(data)
        tab = list(zip(*out))
    return tab


def replay(n, price):
    ctx.prec = 256
    r = R(n) / 10000
    edges, y, tag, m, inv = mesh()
    z = [R(i) / 12 for i in range(-4, 9) if i]
    K = len(z)
    assert len(price) == L * (L + 2) and all(
        len(row) == K and all(type(x) == int for x in row) for row in price
    )
    lam = [[R(x) / 100000 for x in row] for row in price[:L]]
    assert max(abs(x) for row in lam for x in row) < 3
    assert min(min(row) for row in price[L:]) >= 0
    ctx.prec = 96
    debit = loss(edges, r)
    h = [v.min(1) for v in tag]
    s = [(2 * v * (-v * v).exp() / h[i]).sqrt() for i, v in enumerate(tag)]
    A = [x * t for x, t in zip(h, s)]
    dq = [b / (a * t) for b, a, t in zip(m, A, s)]
    tab = kernels(y, inv, r, z)
    budget = [
        [
            (sum(m[j] * tab[i][j][-K + k] for j in range(L)) - debit[i]) / h[i]
            for k in range(K)
        ]
        for i in range(L)
    ]
    indices = {
        (i, j): a
        for a, (i, j) in enumerate((i, j) for i in range(K) for j in range(i, K))
    }
    it = iter(price[L:])
    for i in range(L):
        for j in range(i, L):
            factor = R(1) / 2 if i == j else R(1)
            left, right = ([R(q + 15) / 100000 for q in next(it)] for _ in range(2))
            for k, x in enumerate(z):
                budget[i][k] -= factor * dq[j] * left[k]
                budget[j][k] -= factor * dq[i] * right[k]
                u = A[i] * x
                for l, w in enumerate(z):
                    v = A[j] * w
                    Q = tab[i][j][indices[min(k, l), max(k, l)]]
                    assert (2 * Q - lam[i][k] - lam[j][l]) * s[i] * s[j] * u * v < left[
                        k
                    ] * u * u + right[l] * v * v, (i, j, k, l)
    margin = R(100)
    for row in budget:
        row.insert(4, R(0))
        for a in range(4):
            for b in range(a, (12 - a) // 2 + 1):
                triple = [a, b, 12 - a - b]
                val = sum(row[x] * (x - 4) ** 2 for x in triple) / sum(
                    (x - 4) ** 2 for x in triple
                )
                margin = margin.min(val)
    print(n, margin, flush=True)
    assert margin > R(".049")


def obstruction():
    """Correlate the signs separately on each edge. No joint law is needed."""
    ctx.prec = 256
    edges, y, tag, m, inv = mesh()
    ctx.prec = 112
    r = R(".92")
    debit = loss(edges, r)
    data = json.loads(
        Path(__file__).with_name("three_cell_bernstein_obstruction.json").read_text()
    )
    indices = data["exponents"]
    assert len(indices) == L and all(type(n) == int and 0 <= n <= 211 for n in indices)
    x = [R("4e-6") * R("1.055") ** n for n in indices]
    assert max(x) < R(1) / 3
    sign = data["positive"]
    assert len(sign) == L * (L + 1) // 2 and set(sign) == {"0", "1"}
    tau = [R(1 if c == "1" else -1) for c in sign]
    for j, value in data["exceptions"]:
        assert type(value) == int and abs(value) <= 10**9
        tau[j] = R(value) / 10**9
    assert tau[4665] == tau[5136] == 1 and tau[4671] == -1
    # F_m of a random signed amplitude is even_m + sign * odd_m.
    even = []
    odd = []
    unary = []
    for a in x:
        e = [R(1)]
        o = [R(0)]
        u = [R(0)]
        for n in range(1, M + 1):
            t = R(n) / 3
            phi = R.pi() * n
            c = t.cos_pi()
            s = t.sin_pi()
            e.append(c * (n * a).sin_pi() / (phi * a))
            o.append(s * ((n * a).cos_pi() - 1) / (phi * a))
            u.append(-2 * s * o[-1] / (phi * a))
        even.append(e)
        odd.append(o)
        unary.append(u)
    K = kernels(y, inv, r, None)
    b = [v * a for v, a in zip(m, x)]
    E = sum(w * a * t.min(1) for w, a, t in zip(b, x, tag))
    value = sum(w * a * d for w, a, d in zip(b, x, debit))
    rows = [R(0) for _ in x]
    corr = iter(tau)
    for i in range(L):
        for j in range(i, L):
            t = next(corr)
            rows[i] += t * b[j]
            if j != i:
                rows[j] += t * b[i]
            factor = 1 if i == j else 2
            value += (
                factor
                * m[i]
                * m[j]
                * sum(
                    q
                    * (
                        x[i]
                        * x[j]
                        * (t * even[i][n] * even[j][n] + odd[i][n] * odd[j][n])
                        - (x[i] ** 2 * unary[i][n] + x[j] ** 2 * unary[j][n]) / 2
                    )
                    for n, q in enumerate(K[i][j])
                )
            )
    penalty = 3 * sum(v * abs(t) for v, t in zip(b, rows))
    print("BWP3 maximum possible reserve bounded by", (penalty - value) / E, flush=True)
    assert R(".04753035") < (penalty - value) / E < R(".04753036")


def constants():
    ctx.prec = 256
    d = R(".92")
    g = 1 - d * d
    k = d / g
    r0 = R(".9025")
    a = R("1e-6")
    # The two tails
    assert (a * a).exp() / g < R("6.52")
    assert R("6.52") ** 2 * 6 * a / R(".3") < R(".00086")
    assert 14 * r0 / (1 - r0 * r0) > 68
    assert sum(R(2) * (-2) ** i / (factorial(i) * (2 * i + 1)) for i in range(6)) > R(
        "1.18"
    )
    assert 3 * R.pi() / (4 * R("1.18") * R(68).sqrt()) < R(".25")
    assert ((r0 * T - 2) / (1 - r0 * r0).sqrt()).erfc() / 2 < R(".01")
    # The tilted row at T increases with r since T^2 > 1+r^2.
    assert 2 / (1 + d * d) * (-g * T * T / (2 * (1 + d * d))).exp() < R(".652")
    assert 27 * (2 * a / R(".4") + (-T * T).exp() / R(".16")) < R(".001")
    # Radial interpolation, including the mixed remainder
    rho = R(".74")

    def err(H):
        return (
            4
            * (H / (4 * rho)) ** 10
            * (T * (H + rho) + (H + rho) ** 2 / 2 + k * d * rho**2).exp()
        )

    A = err(R(".3"))
    mix = (2 * k * rho * rho).exp()
    shift = R(".7")
    fourier = (
        400
        * 2
        * (T * T + 2 * k * T * T * (shift.cosh() - 1) - shift * (M + 1)).exp()
        / (g * (1 - (-shift).exp()))
    )
    assert fourier < R("1e-17")
    assert (2 * A + mix * A * A) / g + fourier < R("8e-6")
    edges = mesh()[0]
    for l, u in itertools.pairwise(edges):
        if l < 1:
            small = (
                err(u - l) * (1 + mix * A) / l + 2 * k * (T + rho) * A
            ) / g + fourier / a
            assert 2 * R(".5").exp() * small < R(".0074")
    assert 2 * (T * T / 2).exp() * R("8e-6") < R(".0074")
    assert R("8e-6") * (1 + T * T) < R(".00011")
    assert d * (R.pi() / g).sqrt() < R("4.17")
    # Curvature and refined mesh
    assert (R("13.5") * d + 10 / r0) / g ** R("2.5") * R(".0035") ** 2 / 8 < R(".0039")
    assert R(2) / 3 * R("5.1") * R(-25).exp() < R("1e-10")
    assert R(".049") / R("1.1") - R(".008") - R(".00186") - R(".0039") * T - R(
        ".0000039"
    ) > R(".020")
    assert R(".08") - R(".04") - R(".00086") - R(".0039") * 5 - R(".0000039") > R(
        ".019"
    )
    assert R(".2") - R(".1") - R(".00086") - R(".0039") - R(".0000039") > R(".019")
    # Sharper Bernstein weight on [.8,1.1] at the kink
    assert 1 - sum(R(i - 6) * comb(9, i) * 2**i for i in range(7, 10)) / (
        30 * 3**9
    ) > R(".97")
    assert R(".043") * R(".97") - R(".008") - R(".00186") - R(".0039") * T - R(
        ".0000039"
    ) > R(".018")
    delta = R("4e-6")
    ratio = R("1.055")
    assert delta * ratio**225 > R(2) / 3
    assert (ratio - 1) ** 2 / (4 * ratio) * R("5.001") + 3 * delta**2 / 4 / R(
        "1e-7"
    ) < R(".004")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    constants()
    if not sys.argv[1:] or "9200" in sys.argv[1:]:
        obstruction()
    with lzma.open(
        Path(__file__).with_name("three_cell_bernstein_width_prices.json.xz"), "rt"
    ) as f:
        prices = json.load(f)
    for n in list(map(int, sys.argv[1:])) or rates:
        assert n in rates
        replay(n, prices[str(n)])
