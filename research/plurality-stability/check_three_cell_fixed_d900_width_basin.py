"""Directed fixed-D900 compression and scalar effective-width basin replay."""

import json
from fractions import Fraction as Q

from flint import arb, ctx

from check_three_cell_d900_inner_0888 import probe, probe_vector
from check_three_cell_sharp_aligned_pair import (
    WITNESSES,
    energy,
    enclose,
    gram,
    lower_rows,
    positive_pivots,
    tail,
)


BAND = tuple(map(Q, (".892", ".905", ".913", ".920")))
N = 68
M = 64
FINITE_CAP = Q(".96")
TAIL_CAP = Q(".001")
TOTAL_CAP = FINITE_CAP + TAIL_CAP
PENALTY = Q(2)
ROW_FLOOR = Q(1, 50)
WIDTH_ENERGY = Q(1, 10**715)
D900_RADIUS = Q(1, 10**360)
VARYING_RADIUS = Q(1, 10**362)


def fixed_probe_band():
    ctx.prec = 2000
    direction = probe()
    for lo, hi in zip(BAND[:-1], BAND[1:], strict=True):
        G, factor = gram(lo, hi, N, 4, "reciprocal")
        H = energy(lo, hi, N, M)
        q = G * probe_vector(direction, 2 * N, hi, Q(".90"))
        assert tail(hi, N, M, factor) < enclose(TAIL_CAP)
        pivot = positive_pivots(
            enclose(FINITE_CAP) * G - G * H * G + enclose(PENALTY) * q * q.transpose()
        )
        print("Fixed D900", lo, hi, "cap", TOTAL_CAP,
              "pivot lower", pivot.lower().str(8), flush=True)


def check_lower_rows():
    ctx.prec = 384
    # In the scaled variable x=r^2 t/(1-r^2) the non-origin
    # lower steps are independent of r. The origin coefficient increases.
    for refinement in (1, 4):
        for _, _, coefficient, _ in lower_rows(Q(".88"), refinement):
            assert coefficient > enclose(ROW_FLOOR)


def check_effective_basin():
    ctx.prec = 384
    pi = arb.pi()
    lo = enclose(Q(".88"))
    hi = enclose(Q(".95"))
    assert 1 / (1 - hi * hi) < 11
    assert (1 - hi) / (1 + hi) > enclose(Q(1, 40))
    assert (1-Q('.95'))/(1+Q('.95')) == Q(1, 39)
    assert 2 * lo * lo > 1 - lo * lo
    assert 11 * arb(41).sqrt() < 71
    assert (1 + 2 * (2 * pi / (1 - hi * hi)).sqrt()) < 20

    # Uniform angular score slope on the boundary window.
    assert (arb(2)*pi/3-enclose(Q(1, 4))).cos() < 0
    assert enclose(Q(1, 4)).cos() > enclose(Q(1, 2))
    assert enclose(Q(7, 48)) * (-arb(2)).exp() / (2*pi) > enclose(Q(1, 400))
    assert (-enclose(Q(5, 32))).exp() * (1-(-enclose(Q(1, 2))).exp()) / (4*pi) > enclose(Q(1, 400))
    assert Q(3, 6400) > Q(1, 2500)

    outer = 1500
    inner = enclose(Q(1, 10**30))
    width_cut = enclose(Q(1, 4000))
    eta2 = 2*inner.sqrt() + 39*(-enclose(Q(outer, 39))).exp()
    eta2 += arb(outer).exp() * enclose(WIDTH_ENERGY) / (inner * width_cut**2)
    assert eta2 < enclose(Q(1, 10**14))
    assert (-arb(1)).exp() - (-arb(2)).exp() > enclose(Q(1, 5))

    c = enclose(Q(".999995"))
    exponent = hi**2 / (1-hi**2) * (1-c*c) * outer
    row_prefactor = pi.sqrt()*lo*c/(2*(1-lo*lo).sqrt())
    assert row_prefactor*(-exponent).exp() > 1

    # The width correction has norm at most 3 e_0 in units
    # of the discarded width norm, with e_0 <= 10^-7.
    e_0 = Q(1, 10**7)
    coupling = (2*71+(2*451+20)*3)*e_0
    discarded = 71*e_0 + (451+10+Q(1, 1000))*9*e_0**2
    assert Q(1, 2000)-coupling/2 > Q(1, 5000)
    assert Q(1, 2500)-coupling/2-discarded > Q(1, 5000)

    # Convert the weighted neighborhood to the fixed and varying probes.
    assert PENALTY*D900_RADIUS**2 < (1-TOTAL_CAP)*ROW_FLOOR*WIDTH_ENERGY
    assert 2*VARYING_RADIUS**2 < Q(1, 20000)*ROW_FLOOR*WIDTH_ENERGY
    assert 1 - TOTAL_CAP - PENALTY/Q(54) > Q(1, 1000)
    bank = json.loads(WITNESSES.read_text())
    cover = [bank["checks"][i] for i in bank["cover"]]
    assert Q(cover[0]["lower"]) == Q(".88")
    assert Q(cover[-1]["upper"]) == Q(".95")
    assert all(Q(a["upper"]) == Q(b["lower"]) for a, b in zip(cover[:-1],cover[1:],strict=True))
    for entry in cover:
        assert Q(entry["c"]) < 1-Q(1, 20000)
        assert Q(entry["tau"][0]) < 2
    print("Effective weighted small-width comparison and probe radii verified", flush=True)


if __name__ == "__main__":
    check_lower_rows()
    check_effective_basin()
    fixed_probe_band()
