"""Directed checks for local rounding in the aligned three-cell problem."""

import ctypes as ct
import itertools
import subprocess
import tempfile
from pathlib import Path

from flint import arb as R
from flint import arb_mat, ctx

from check_three_cell_gram_prices import (
    DEN,
    allowances,
    check_knot,
    mesh_width,
    trig,
    triples,
)
from check_three_cell_reciprocal_widths import compact, data, interpolation, small


def projected(sq, tags, h, t, c, tab, D, er):
    # Project onto the constant angular harmonic's radial row.
    proj = []
    rest = []
    quad = []
    L = len(tags)
    for i in range(L):
        anchor = [t[j] * tab[i][j][0] for j in range(L)]
        norm = sum(x * x for x in anchor).sqrt()
        assert norm > 0
        anchor = [v / norm for v in anchor]
        row = [R(0)]
        rr = [R(0)]
        qq = [R(0)]
        for k in range(1, len(c)):
            col = [t[j] * tab[i][j][k] * c[k] for j in range(L)]
            dot = sum(x * zj for x, zj in zip(col, anchor))
            row.append(dot)
            rr.append(sum((x - dot * zj) ** 2 for x, zj in zip(col, anchor)).sqrt())
            peak = R(0)
            for j in range(L):
                peak = peak.max(abs(tab[i][j][k]) / h[j])
            qq.append(peak * k * R.pi() / 4)
        proj.append(row)
        rest.append(rr)
        quad.append(qq)
    signed = (arb_mat(proj) * arb_mat(D)).table()
    absD = arb_mat([[abs(v) + err for v in row] for err, row in zip(er, D)])
    rem = (arb_mat(rest) * absD).table()
    Q = (arb_mat(quad) * absD).table()
    pert = []
    for i in range(L):
        e = sum(abs(v) * eps for v, eps in zip(proj[i], er))
        pert.append(
            [
                ((abs(v) + e) ** 2 + w * w).sqrt() + sq * q
                for v, w, q in zip(signed[i], rem[i], Q[i])
            ]
        )
    return pert


def large(n, *, costs=None, path=None, minimum=30):
    ctx.prec = 384
    grid = mesh_width(128, 1100)
    if costs is None:
        rounding(grid, n)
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
        return check_knot(
            lib,
            n,
            z,
            tr,
            F,
            D,
            grid=compact(False)[1],
            top_panel=14,
            path=path
            or src.with_name(
                "three_cell_reciprocal_widths_9280.xz"
                if n == 9280
                else "three_cell_local_rounding_9300.xz"
            ),
            checks=[
                (
                    costs
                    or (".0113" if n == 9280 else [".00965"] * 128 + [".01075"] * 128),
                    minimum,
                )
            ],
            error_units=5 if n == 9280 else 2,
            max_charge=48,
        )


def rounding(grid, n):
    r = R(n) / 10000
    cost = R.pi().sqrt() * r / (1 - r * r).sqrt()
    assert cost < R("4.485")
    assert len(grid) == 256
    for side, cap in [(grid[:128], ".00892"), (grid[128:], ".01004")]:
        for x, y in itertools.pairwise(side):
            assert x * y > 0
            assert cost * ((R(y) - x) / (x + y)) ** 2 < R(".0099" if n == 9280 else cap)


def margins():
    allowances()
    ctx.prec = 384
    interpolation(R(".93"), R(".00012"), R(".00028"))
    # Off-zero rounding and the two curvature reserves
    for slope, variance, chord in [(1130, 990, 112), (965, 892, 43), (1075, 1004, 43)]:
        assert slope >= variance + 28 + chord
    assert (R(".00112").sqrt() + R(".00043").sqrt()) ** 2 > 4 * R(".00069")
    assert R("8.5") * R(".002") ** 2 / (
        8 * R(".92") * (1 - R(".93") ** 2) ** R("2.5")
    ) < R(".00069")
    # At zero the sum of all three variances is at most 2d^2/3.
    assert (
        R("4.485") * 2 / 3 * R("4e-6") ** 2 * R.pi().sqrt() / 2
        < R(".00118") * R(".00019") ** 2
    )
    assert R.pi().sqrt() * R(1).erf() + R(-1).exp() < R("1.87")
    assert 9 * R("1.87") * (R("2e-6") / R(".68") + R("-12.25").exp() / R(".44")) < R(
        ".00024"
    )
    common = R(".00118") + R(".00031") + R(".001")
    assert R(".003") * R(".97") - R(".00012") - R(".00024") - R(".00003") > common
    assert R(".15") - R(".11") - 18 * R(".00069") - R(".005") > common
    assert R(".2") - R(".17") > common
    print("Local rounding allowances passed", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    margins()
    for n in (9280, 9300):
        large(n)
    params = data()
    for n, bound in [(9300, ".00035"), (9325, ".00035"), (9350, ".00028")]:
        small(R(n) / 10000, params, R(bound), R(".005"), projected)
