"""Directed replay for THREE_CELL_REFINED_WIDTHS.md: the GPW1 pair and triple tests with the AR1 rounding
charges on the refined width grid of 255 knots per sign, and the continuum allowances of RF1.
Requires python-flint, NumPy and g++ with OpenMP.  Run with assertions enabled.

    python3 check_three_cell_refined_widths.py            replays every slab
    python3 check_three_cell_refined_widths.py LEFT       replays the slab starting at LEFT, e.g. 9330
    python3 check_three_cell_refined_widths.py N MINIMUM  replays the stored files of one rate only
"""

import ctypes as ct
import itertools
import lzma
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from flint import arb as R
from flint import ctx

from check_three_cell_gram_prices import DEN, allowances, check_knot, mesh_width, trig, triples
from check_three_cell_local_rounding import projected
from check_three_cell_reciprocal_widths import compact, data, interpolation, small

ROOT = Path(__file__).parent
COUNT = 255
UNITS = 2**18
FEE = R(".00043")
# left, right: rates times 10000.  p0: reserve per unit energy in units of 1/10000.  spare: what the left
# certificate leaves per unit radius-weighted energy.  root: small-energy radius.  zero: allowance for the
# intervals at zero.  chord: RW chord coefficient.  scale: bound for c_r at the right end.
SLABS = [
    dict(left=9325, right=9330, p0=12, spare=".00003", root=".00035", zero=".00036", chord=".000048", scale="4.6", refined=False),
    dict(left=9330, right=9335, p0=13, spare=".00008", root=".00032", zero=".00043", chord=".000049", scale="4.62", refined=True),
]


def caps(n, grid):
    """Six-digit signwise caps v with c_r (u-l)^2 < v (u+l)^2 on adjacent knots, checked in Arb."""
    r = R(n) / 10000
    scale = R.pi().sqrt() * r / (1 - r * r).sqrt()
    out = []
    for side in (grid[:COUNT], grid[COUNT:]):
        worst = max(
            float(scale) * ((y - x) / (x + y)) ** 2 for x, y in itertools.pairwise(side)
        )
        cap = R(round(worst * 10**6) + 2) / 10**6
        for x, y in itertools.pairwise(side):
            assert x * y > 0
            assert scale * (R(y) - x) ** 2 < cap * (R(x) + y) ** 2
        out.append(cap)
    return scale, out


def costs(n, grid, low, high):
    """AR1 (4) for the stored multipliers and the resulting radius debit at each knot."""
    with lzma.open(ROOT / f"three_cell_refined_widths_{n}_fees.xz", "rb") as f:
        price = np.frombuffer(f.read(), dtype="<i4").reshape(172, 2 * COUNT)
    assert 0 <= price.min() and price.max() < 4 * UNITS
    for side in range(2):
        for j in range(COUNT * side, COUNT * side + COUNT - 1):
            a, b = abs(grid[j]), abs(grid[j + 1])
            assert grid[j] * grid[j + 1] > 0
            assert all(
                a * int(row[j]) + b * int(row[j + 1]) >= (a + b) * UNITS for row in price
            )

    def row(i):
        return [
            FEE + (low if j < COUNT else high) * int(v) ** 2 / (UNITS * UNITS)
            for j, v in enumerate(price[i])
        ]

    return row


def large(n, minimum, bound="4.62"):
    ctx.prec = 384
    grid = mesh_width(COUNT, 1050)
    assert len(grid) == 2 * COUNT
    scale, (low, high) = caps(n, grid)
    print(n, "rounding coefficient below", float(scale.upper()), "caps", float(low), float(high), flush=True)
    assert scale < R(bound)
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
                f"-DPRICE_WIDTHS={2 * COUNT}",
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
            path=ROOT / f"three_cell_refined_widths_{n}.xz",
            checks=[(costs(n, grid, low, high), minimum)],
            error_units=2,
            max_charge=48,
        )


def margins(slab):
    allowances()
    ctx.prec = 384
    left, right = R(slab["left"]) / 10000, R(slab["right"]) / 10000
    p0 = R(slab["p0"]) / 10000
    if slab["refined"]:
        interpolation(left, R(".00016"), R(".00035"))
    # Kernel interpolation at the right end, per unit energy and per unit radius-weighted energy.
    interpolation(right, R(".00016"), R(".00035"))
    # Reserves per unit radius-weighted energy at the two ends.
    spare = [R(slab["spare"]), FEE - R(".00035")]
    assert min(spare) > 0
    # RW chord coefficient on the slab and the square identity of RW2.
    chord = R(slab["chord"])
    assert R("8.5") * (right - left) ** 2 / (8 * R(".92") * (1 - right**2) ** R("2.5")) < chord
    assert (spare[0].sqrt() + spare[1].sqrt()) ** 2 > 4 * chord
    # Intervals incident to zero, for E at least the square of the small-energy radius.
    zero = R(slab["zero"])
    assert R(slab["scale"]) * 2 / 3 * R("4e-6") ** 2 * R.pi().sqrt() / 2 < zero * R(slab["root"]) ** 2
    common = zero + R(".00031") + R(".00005")
    assert R(".97") * p0 - R(".00016") - R(".00024") - R(".00003") > common
    assert R(".15") - R(".11") - 18 * chord - R(".005") > common
    assert R(".2") - R(".17") > common
    assert R(".86") - R(".11") > common
    # Small energies as in RW1 with the chord of this slab.
    assert R(".005") - R(".002") - chord - R(".00003") - R(".00031") > R(".001")
    assert R(".064") - R(".009") - 18 * chord - R(".005") - R(".00031") > R(".001")
    print(slab["left"], slab["right"], "continuum allowances passed", flush=True)

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv) > 2:
        large(int(sys.argv[1]), float(sys.argv[2]))
    else:
        for slab in SLABS:
            if len(sys.argv) > 1 and slab["left"] != int(sys.argv[1]):
                continue
            margins(slab)
            # LR2 at the right end with the small-energy radius of the slab.
            small(R(slab["right"]) / 10000, data(), R(slab["root"]), R(".005"), projected)
            if slab["refined"]:
                large(slab["left"], slab["p0"], slab["scale"])
            large(slab["right"], slab["p0"], slab["scale"])