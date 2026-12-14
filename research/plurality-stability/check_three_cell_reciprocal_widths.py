"""Continuum and Gram tests for the independent circular arcs. Requires python-flint and NumPy."""

import ctypes as ct
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from flint import arb as R
from flint import arb_mat, ctx

from check_three_cell_bernstein_width_prices import M, kernels, loss, mesh
from check_three_cell_gram_prices import (
    DEN,
    allowances,
    check_knot,
    mesh_width,
    trig,
    triples,
)


def compact(short=True):
    edges = [
        R(x) / 10**6 for x in [1, 50, 1000, 6000, 20000, 50000, 100000, 180000, 300000]
    ]
    edges.extend(R(x) / 10 for x in range(5, 30 if short else 36, 3))
    return 9, edges, 14


def data(short=True):
    ctx.prec = 384
    N, edges, top = compact(short)
    L = (len(edges) - 1) * N + 1
    assert edges[top] > R("1.9999") and edges[top - 1] < 2
    _, y, tags, m, inv = mesh(edges, N=N, L=L)
    h = [v.min(1) for v in tags]
    assert all(v > 0 for v in h)
    return N, edges, top, y, tags, h, m, inv


def tables(r, params):
    N, edges, top, y, _tags, _h, m, inv = params
    L = len(y)
    ctx.prec = 128
    debit = loss(edges, r, N=N, L=L, T=edges[-1], top_panel=top)
    tab = kernels(y, inv, r, None, N=N, L=L)
    W = arb_mat(
        [
            [sum(m[j] * tab[i][j][k] for j in range(L)) for k in range(M + 1)]
            for i in range(L)
        ]
    )
    return debit, tab, W


def positive(matrix):
    # Floating-point nomination. Strict diagonal dominance in Arb proves positivity.
    array = np.array(matrix.tolist(), float)
    C = np.linalg.inv(np.linalg.cholesky(array))
    P = arb_mat([[R(round(x * 2**36)) / 2**36 for x in row] for row in C])
    prod = (P * matrix * P.transpose()).table()
    assert all(
        row[i] - sum(abs(v) for j, v in enumerate(row) if i != j) > R(".99")
        for i, row in enumerate(prod)
    )


def small(r, params, sq, fee, perturbation=None):
    _, _, _, y, tags, h, m, _ = params
    L = len(y)
    debit, tab, W = tables(r, params)
    pi = R.pi()
    z = [R(j) / 1200 for j in range(-400, 801)]
    a = [R(0)]
    c = [R(1)]
    er = [R(0)]
    D = [[R(0)] * len(z)]
    for j in range(1, M + 1):
        f = j * pi
        c.append((R(j) / 3).cos_pi())
        a.append((R(j) / 3).sin_pi() / f)
        er.append(f**3 / (12 * 8 * 1200**2))
        D.append(
            [
                (c[j] - (((R(j) / 3 + j * x).sin_pi() / f - a[j]) / x)) / x
                if k != 400
                else a[j] * f * f / 2
                for k, x in enumerate(z)
            ]
        )
    V = arb_mat([[2 * ak * d for d in row] for ak, row in zip(a, D)])
    raw = (W * V).table()
    W = W.table()
    t = [(mi / hi).sqrt() for mi, hi in zip(m, h)]
    if perturbation is not None:
        pert = perturbation(sq, tags, h, t, c, tab, D, er)
    else:
        Rnorm = arb_mat(
            [
                [
                    sum(tab[i][j][k] ** 2 * t[j] ** 2 for j in range(L)).sqrt()
                    for k in range(M + 1)
                ]
                for i in range(L)
            ]
        )
        pert = (
            Rnorm * arb_mat([[abs(v) + err for v in row] for err, row in zip(er, D)])
        ).table()
    B = []
    z2 = [v**2 for v in z]
    for i in range(L):
        offset = (
            debit[i]
            + sum(abs(2 * ak * w) * e for ak, w, e in zip(a, W[i], er))
            + fee * tags[i]
        )
        lower = [
            (v - offset - 2 * sq * cost) / h[i] for v, cost in zip(raw[i], pert[i])
        ]
        assert all(v > 0 for v in lower)
        inv = [1 / v for v in lower]
        variance = sq**2 / (m[i] * h[i]) + 1 / R(4 * 1200**2)
        slopes = np.r_[0.0, 1.4 ** np.arange(-10, 26)]
        candidates = (np.array(inv, float) - slopes[:, None] * np.array(z2, float)).max(
            1
        ) + slopes * float(variance)
        b = R(round(slopes[candidates.argmin()] * 2**24)) / 2**24
        assert b >= 0
        # Max of interval bounds, independent of the nomination.
        maximum = R(0)
        for v, x in zip(inv, z2):
            maximum = maximum.max(v - b * x)
        B.append(maximum + b * variance)
    C = [v**2 for v in c]
    matrix = arb_mat(
        [
            [
                (1 / B[i] if j == i else R(0))
                + t[i] * t[j] * (20 - sum(k * v for k, v in zip(tab[i][j], C)))
                for j in range(L)
            ]
            for i in range(L)
        ]
    )
    positive(matrix)
    print("Reciprocal width test passed", r, flush=True)


def large(n):
    ctx.prec = 384
    grid = mesh_width(128, 1100)
    z = [R(t) / DEN for t in grid]
    tr = triples(grid)
    F, D = trig(z)
    with tempfile.TemporaryDirectory() as tmp:
        so = Path(tmp) / "check.so"
        src = Path(__file__).with_name("check_three_cell_gram_prices.cpp")
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-fopenmp",
                "-fPIC",
                "-shared",
                "-DPRICE_NODES=172",
                "-DPRICE_WIDTHS=256",
                str(src),
                "-o",
                str(so),
            ],
            check=True,
        )
        lib = ct.CDLL(str(so))
        lib.corrections.argtypes = [ct.c_void_p] * 7
        lib.corrections.restype = ct.c_int
        check_knot(
            lib,
            n,
            z,
            tr,
            F,
            D,
            grid=compact(False)[1],
            top_panel=14,
            path=src.with_name(f"three_cell_reciprocal_widths_{n}.xz"),
            checks=[(".0136" if n == 9250 else ".0105", 52)],
            max_charge=48,
        )


def interpolation(rate, budget, radius_fee=0):
    T = R("3.5")
    g = 1 - rate**2
    k = rate / g
    gamma = k * rate
    p = R(".8")
    assert p**2 > (T + R(".3")) ** 2 / (
        4 * (R(".92") ** 2 / (1 - R(".92") ** 2) - R(".5")) ** 2
    )

    def cost(H):
        return (
            4
            * (H / (4 * p)) ** 10
            * (
                T * H + H**2 / 2 + gamma * p**2 + (T + H) ** 2 / (4 * (gamma - R(".5")))
            ).exp()
        )

    A = cost(R(".3"))
    ex = (2 * k * p**2).exp()
    f = (
        800
        * (T**2 + 2 * k * T**2 * (R(".7").cosh() - 1) - 145 * R(".7")).exp()
        / (g * (1 - R("-.7").exp()))
    )
    err = (2 * A + A * A * ex) / g + f
    mixed = (1 + T**2) * err
    # For y >= 1, exp(y^2/2)/y is increasing.
    assert radius_fee >= 0
    assert 2 * R(".5").exp() * err + mixed < budget
    assert 2 * (T**2 / 2).exp() * err + mixed < budget + T * radius_fee
    for edges in (mesh()[0], compact(False)[1]):
        for l, u in itertools.pairwise(edges):
            if l < 1:
                assert (
                    2
                    * R(".5").exp()
                    * (
                        (cost(u - l) * (1 + A * ex) / l + 2 * k * (T + p) * A) / g
                        + f / edges[0]
                    )
                    + mixed
                    < budget
                )


def curvature():
    for r in [R(".92"), R(".935")]:
        t = r * r

        def cover(x, y, a, b, t=t):
            c = R(x).union(R(y))
            s = R(a).union(R(b))
            v = 1 - c * c
            u = v * s * s
            A = R.pi().sqrt() * c * (-u).exp() * (-c * s).erfc()
            B = A * (4 * u * u - (6 + 6 * t) * u + 3 * t) + s * (-s * s).exp() * (
                2 - (4 + 6 * t) * v + 4 * v * u
            )
            if B > R("-6.9") and B < 10:
                return
            assert max(y - x, b - a) > 1e-6
            if y - x > b - a:
                cover(x, (x + y) / 2, a, b)
                cover((x + y) / 2, y, a, b)
            else:
                cover(x, y, a, (a + b) / 2)
                cover(x, y, (a + b) / 2, b)

        cover(-1, 1, 0, 4)
        for j in range(8000):
            u = (R(j) / 1000).union(R(j + 1) / 1000)
            p = (4 * u * u - (6 + 6 * t) * u + 3 * t) * (-u).exp()
            assert p > R("-1.81") and p < R("2.64")
    assert (4 * 64 + 12 * 8 + 3) * R(-8).exp() < 1
    assert 4 * R(-16).exp() * (12 + 4 * 16) < R(".001")
    assert 2 * R.pi().sqrt() * R("1.81") + R(".001") < R("6.9")
    assert 2 * R.pi().sqrt() * R("2.64") + R(".001") < 10
    for r, span, fee in [(9250, 50, 37), (9280, 30, 15), (9350, 25, 13)]:
        assert (
            R("8.5")
            / (R(".92") * (1 - (R(r) / 10000) ** 2) ** R("2.5"))
            * (R(span) / 10000) ** 2
            / 8
            < R(fee) / 10000
        )


def margins():
    allowances()
    ctx.prec = 384
    interpolation(R(".928"), R(".001"))
    interpolation(R(".935"), R(".002"))
    curvature()
    a = R("1e-6")
    g = 1 - R(".92") ** 2
    d = 1 - R(".935") ** 2
    # Row and tail estimates
    low = (2 * a * a / d).exp() / d
    assert 2 * a * low**2 * ((R.pi() * g).sqrt() + g * (-1 / g).exp()) / R(".3") < R(
        ".00031"
    )
    assert a * a * low / a < R(".00001")
    assert 2 * R(".92") / g * R("2.9") * 2 > 69
    assert 1 / R(".9") + 69 * R.pi() ** 2 / 2 * (-R(".45") * 69).exp() < R("1.12")
    assert 1 - 3 / R.pi() * R("1.12") / (R("1.18") * R(69).sqrt()) > R(".88")
    assert ((R(".92") * R("2.9") - 2) / g.sqrt()).erfc() / 2 < R(".01")
    sig = d / (2 - d)

    def tilt(y):
        return (1 + sig) * (-sig * y * y / 2).exp()

    assert tilt(R("2.9")) + R(".064") < R(".88") * R(".99")
    assert tilt(R("3.5")) + R(".15") < R(".88") * R(".99")
    assert tilt(14) < R(".002") and tilt(18) < R(".001")
    assert 2 * (-16 / (2 * g / (2 - g))).exp() / a < R(".00001")
    assert (-((18 * R(".065")) ** 2) / g).exp() / R(".065") < R(".0024")
    assert 2 * (-(14**2) / g).exp() / a < R(".00001")
    # Leakage, rounding, reserve
    assert 40 * 2 * a < R(".001") and 40 * R("-8.41").exp() < R(".009")
    assert 27 * (2 * a / R(".4") + R("-12.25").exp() / R(".16")) < R(".001")
    for rate, c, fee in [(".925", "4.32", ".0099"), (".928", "4.42", ".0101")]:
        assert R.pi().sqrt() * R(rate) / (1 - R(rate) ** 2).sqrt() < R(c)
        assert R(c) * R(".1") ** 2 / R("4.4") < R(fee)
    assert R("4.42") * 3 * R("4e-6") ** 2 / 4 / R(".00019") ** 2 < R(".00147")
    assert R(".0125") - R("3.5") * (R(".0107") - R(".00925")) > R(".0052")
    for slope, rounding, chord in [(107, 70, 37), (136, 99, 37), (105, 101, 4)]:
        assert slope >= rounding + chord
    assert (R(".0037").sqrt() + R(".0004").sqrt()) ** 2 > 4 * R(".0015")
    for p, q, leak, tail, chord, err, delta in [
        (".0052", ".0107", ".04", ".15", ".0037", ".001", ".00147"),
        ("0", ".005", ".009", ".064", ".0013", ".002", "0"),
    ]:
        common = R(".00031") + R(delta) + R(".001")
        assert R(".2") - R(".1") > common
        assert R(tail) - R(leak) - 18 * R(chord) - R(".005") > common
        if p == "0":
            assert R(q) - R(chord) - R(err) - R(".00003") > common
        else:
            assert R(".97") * R(p) - R(err) - R(".001") - R(".00003") > common
    print("Continuum allowances passed", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    margins()
    targets = sys.argv[1:] or ["small", "9250", "9280"]
    for target in targets:
        if target == "small":
            params = data()
            for n in range(9200, 9301, 25):
                small(R(n) / 10000, params, R(".00019"), R(".005"))
            for n in range(9300, 9351, 25):
                small(R(n) / 10000, params, R(".00013"), R(".012"))
        else:
            assert target in ("9250", "9280")
            large(int(target))
