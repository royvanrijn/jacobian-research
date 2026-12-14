"""Directed replay of the finite Gram prices. Requires python-flint and NumPy."""

import ctypes as ct
import itertools
import lzma
import subprocess
import sys
import tempfile
from bisect import bisect_right
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np
from check_three_cell_bernstein_width_prices import (
    L,
    M,
    constants,
    kernels,
    loss,
    mesh,
    rates,
)
from flint import arb as R
from flint import arb_mat, ctx

ROOT = Path(__file__).parent
K = 298
PAIRS = L * (L + 1) // 2
UNIT = 1 << 24
DEN = 3 * 10**12


def mesh_width(count=149, ratio=1085):
    with localcontext() as c:
        c.prec = 48
        low = 12_000_000

        def side(end):
            # Only the resulting integers enter the proof.
            return [
                round(low * (Decimal(end) / low) ** (Decimal(j) / (count - 1)))
                for j in range(count)
            ]

        minus, plus = side(DEN // 3), side(2 * DEN // 3)
    for vals, k in [(minus, 1), (plus, 2)]:
        assert vals[0] == low and 3 * vals[-1] == k * DEN
        assert all(
            1000 * a < 1000 * b <= ratio * a for a, b in itertools.pairwise(vals)
        )
    return [-a for a in minus[::-1]] + plus


def triples(grid):
    # Check every vertex on a slice where the sum of deviations is zero.
    G = sorted(grid + [0])
    idx = {x: i for i, x in enumerate(grid + [0])}
    rows = []
    for i, x in enumerate(G):
        for y in G[i:]:
            w = -x - y
            if (x == 0 and y == 0) or not G[0] <= w <= G[-1]:
                continue
            j = min(len(G) - 2, bisect_right(G, w) - 1)
            l, u = G[j : j + 2]
            weights = [
                x * x * (u - l),
                y * y * (u - l),
                l * l * (u - w),
                u * u * (w - l),
            ]
            assert sum(weights) > 0 and min(weights) >= 0
            rows.append(
                (
                    [idx[t] for t in (x, y, l, u)],
                    [(v << 28) // sum(weights) for v in weights],
                )
            )
    return np.array(rows, dtype=np.int64).transpose(1, 2, 0)


def fixed(x, unit=UNIT):
    a = (
        round(float(x) * unit)
        if unit <= 1 << 36
        else int((x * unit + R(1) / 2).mid().floor().unique_fmpz())
    )
    assert abs(x * unit - a) < 1
    return a


def trig(z):
    K = len(z)
    F = [[R(1)] * K]
    D = [[R(0)] * K]
    for m in range(1, M + 1):
        a = (R(m) / 3).sin_pi() / (R.pi() * m)
        c = (R(m) / 3).cos_pi()
        vals = [(((R(m) / 3 + m * x).sin_pi() / (R.pi() * m)) - a) / x for x in z]
        F.append(vals)
        D.append([2 * a * (c - b) / x for b, x in zip(vals, z)])
    f = np.array([[fixed(x) for x in row] for row in F], dtype=np.int32)
    assert np.abs(f.astype(np.int64)).max() <= UNIT
    return f, arb_mat(D)


def radial(r, edges, y, tags, m, inv, s, h, D, top_panel=10):
    L = len(y)
    debit = loss(edges, r, L=L, top_panel=top_panel)
    tab = kernels(y, inv, r, None, L=L)
    W = arb_mat(
        [
            [sum(m[j] * tab[i][j][k] for j in range(L)) for k in range(M + 1)]
            for i in range(L)
        ]
    )
    wd = (W * D).table()
    U = np.array(
        [[fixed((a - debit[i]) / h[i]) - 1 for a in row] for i, row in enumerate(wd)],
        dtype=np.int64,
    )
    rows = []
    for i in range(L):
        for j in range(i, L):
            factor = s[i] * s[j]
            row = [fixed(factor * v) for v in tab[i][j]]
            assert sum(map(abs, row)) <= 64 * UNIT
            rows.append(row)
    return U, np.array(rows, dtype=np.int32)


def check_knot(
    lib,
    n,
    z,
    tr,
    F,
    D,
    *,
    grid=None,
    top_panel=10,
    path=None,
    checks=((".007", 195), (".00925", 125)),
    max_charge=32,
    error_units=5,
):
    K = len(z)
    ctx.prec = 384 if grid is not None else 256
    edges, y, tags, m, inv = (
        mesh(grid, L=9 * (len(grid) - 1) + 1) if grid is not None else mesh()
    )
    L = len(y)
    PAIRS = L * (L + 1) // 2
    h = [v.min(1) for v in tags]
    s = [(2 * v * (-v * v).exp() / h[i]).sqrt() for i, v in enumerate(tags)]
    q = np.array(
        [fixed(m[i] / (h[i] * s[i] * s[i]), 1 << 36) + 1 for i in range(L)],
        dtype=np.int64,
    )
    assert min(q) > 0 and sum(map(int, q)) < 4 << 36
    ctx.prec = 112
    U, ker = radial(R(n) / 10000, edges, y, tags, m, inv, s, h, D, top_panel)
    print(n, "radial table checked", flush=True)
    with lzma.open(path or ROOT / f"three_cell_gram_prices_{n}.xz", "rb") as file:
        prices = np.frombuffer(file.read(), dtype="<i4").reshape((4 * L + 2 * PAIRS, K))
    params = prices[: 4 * L].reshape(L, 4, K)
    assert np.abs(params[:, 0].astype(np.int64)).max() <= 3 << 20
    assert np.abs(params[:, 1:].astype(np.int64)).max() <= 2 << 20
    H = np.ascontiguousarray(prices[4 * L :], dtype=np.int32)
    assert H.min() >= 0 and H.max() <= max_charge << 14 and max_charge <= 64
    S = np.array([fixed(a) for a in s], dtype=np.int32)
    assert 0 < min(S) and max(S) <= 2 * UNIT
    P = np.array(
        [
            [[fixed(s[i] * int(x) / (1 << 20)) for x in row] for row in par]
            for i, par in enumerate(params)
        ],
        dtype=np.int32,
    )
    assert (
        np.abs(P[:, 0].astype(np.int64)).max() <= 6 * UNIT
        and np.abs(P[:, 1:].astype(np.int64)).max() <= 4 * UNIT
    )
    X = np.array(
        [[fixed(s[i] * h[i] * x, 1 << 62) for x in z] for i in range(L)], dtype=np.int64
    )
    assert np.abs(X).min() > 1 << 24 and np.abs(X).max() < 1 << 62
    extra = np.zeros_like(H)
    args = [X, P, S, F, ker, H, extra]
    assert all(t.flags.c_contiguous and t.dtype.isnative for t in args)
    assert lib.corrections(*[t.ctypes.data for t in args]) == 0
    print(n, "largest correction", extra.max() / 2**14, flush=True)
    # GPW1 uses five units. The same coefficient error permits two.
    delta = R(1) / 2**24 + R(1) / 2**36
    assert 2 <= error_units <= 5
    assert R(".00005") + (250 + 2 * 64) * (2 * delta + delta**2) < (
        error_units / R(1 << 14) * (1 - delta) ** 2
    )
    H = H.astype(np.int64) + extra + error_units
    assert 0 <= H.min() and H.max() <= 64 << 14
    total = np.zeros((L, K), dtype=np.int64)
    for t, (i, j) in enumerate(zip(*np.triu_indices(L))):
        mul = 1 if i == j else 2
        total[i] += mul * q[j] * H[2 * t]
        total[j] += mul * q[i] * H[2 * t + 1]
    # total in units 2^-51, U in units 2^-24 rounded down.
    assert np.abs(U).max() < 256 * UNIT
    residual = U - ((total + (1 << 27) - 1) >> 27)
    idx, weight = tr
    for slope, minimum in checks:
        least = 1 << 62
        for i, row in enumerate(residual):
            if callable(slope):
                charge = np.array(
                    [fixed(x * tags[i] / h[i]) + 1 for x in slope(i)], dtype=np.int64
                )
                assert charge.shape == (K,) and charge.min() > 0
            elif isinstance(slope, list):
                assert len(slope) == K
                charge = np.array(
                    [fixed(R(x) * tags[i] / h[i]) + 1 for x in slope], dtype=np.int64
                )
            else:
                charge = fixed(R(slope) * tags[i] / h[i]) + 1
            values = np.append(row - charge, 0)
            assert np.abs(values).max() < 512 * UNIT
            val = (values[idx] * weight).sum(axis=0).min()
            if int(val) < least:
                least = int(val)
                worst = i
        print(
            n,
            "slope",
            slope if isinstance(slope, str) else "local",
            "reserve lower bound",
            least / (1 << 52) - 4 * 512 / (1 << 28),
            "index",
            worst,
            flush=True,
        )
        assert (least - 4 * 512 * UNIT) * 10000 > minimum * (1 << 52)
    return tags, residual


def allowances():
    ctx.prec = 128
    d = R(".92")
    r = R(".9025")
    # Bound exp(-u) times the polynomial multiplying A in the row curvature.
    for rate in [r, d]:
        for j in range(8000):
            a = R(j) / 1000
            b = R(j + 1) / 1000
            lo = 4 * a * a - (6 + 6 * rate**2) * b + 3 * rate**2
            hi = 4 * b * b - (6 + 6 * rate**2) * a + 3 * rate**2
            assert max(abs(lo), abs(hi)) * (-a).exp() < R("2.55")
    assert (4 * 64 + 12 * 8 + 3) * R(-8).exp() < R("2.55")
    assert (R("-.5").exp() / R(2).sqrt()) < R(".43")
    assert (R("1.5") ** R("1.5")) * R("-1.5").exp() < R(".411")
    assert (2 + 6 * d * d) * R(".43") < R("3.05") and 2 * R(".43") + 4 * R(".411") < R(
        "3.05"
    )
    assert (2 * R.pi().sqrt() * R("2.55") + R("3.05")) / r / (1 - d * d) ** R(
        "2.5"
    ) * R(".0035") ** 2 / 8 < R(".00225")
    assert R("4.17") * R(".085") ** 2 / (4 * R("1.085")) < R(".007")
    assert R("4.17") * 3 * R("4e-6") ** 2 / 4 / R("1e-7") < R(".00051")
    assert R(".0125") * R(".97") - R(".008") - R(".00186") - R(".00051") - R(
        ".00000225"
    ) > R(".0017")
    assert R(".0195") * R(".97") - R(".008") - R(".00186") - R(".00051") > R(".0085")
    assert R(".04") - R(".00086") - 5 * R(".00225") - R(".00051") - R(".00000225") > R(
        ".0085"
    )
    # Integer pair error. Both arguments are scaled by the same power of two.
    delta = R(1) / 2**24 + R(1) / 2**36
    assert (2 * (145 + 64 * 3) + 2 * 2 * (6 + 2) + 6 * (4 + 4) + 1) / R(UNIT) < R(
        ".00005"
    )
    assert (
        R(".00005") + (250 + 2 * 64) * (2 * delta + delta**2)
        < 5 / R(1 << 14) * (1 - delta) ** 2
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    constants()
    allowances()
    ctx.prec = 128
    grid = mesh_width()
    z = [R(t) / DEN for t in grid]
    tr = triples(grid)
    F, D = trig(z)
    with tempfile.TemporaryDirectory() as tmp:
        so = Path(tmp) / "check.so"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-fopenmp",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(so),
            ],
            check=True,
        )
        lib = ct.CDLL(str(so))
        lib.corrections.argtypes = [ct.c_void_p] * 7
        lib.corrections.restype = ct.c_int
        for n in list(map(int, sys.argv[1:])) or rates:
            assert n in rates
            check_knot(lib, n, z, tr, F, D)


if __name__ == "__main__":
    main()
