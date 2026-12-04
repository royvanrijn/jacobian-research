"""Directed angular endpoint and chord checks for the physical D875 probe."""

import argparse
import json
import lzma
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_mat, ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_high_rate_radial_transport import ROWS, verify_conditional_bridge, verify_rows
from check_three_cell_radial_angular_prices import (
    enclose, laguerre_gram, positive_pivots, verify, verify_quantile_caps,
)
from check_three_cell_radial_angular_probe_transition import probe_vector, verify_chord, verify_endpoint
from check_three_cell_radial_support_pressure import RATIO_ROWS
from check_three_cell_sharp_angular_diagonal import WITNESSES, sharp_gram, sharp_rows


RECEIPT = Path(__file__).with_name("three_cell_radial_angular_d875.json.xz")
REFERENCE = Fraction(7, 8)
ROW_START = Fraction(".835")
INNER_RADIUS = Fraction(".0092")
OUTER_RADIUS = Fraction(".025")
ENDPOINTS = (
    (".855", ".0000094", ".930", ".9295", (".3046", ".2328"), (
        (0, ".0092", ".012"), (1, ".012", ".020"), (1, ".018", ".025"),
    )),
    (".860", ".0000104", ".953", ".9525", (".3044", ".2326"), (
        (0, ".0092", ".0115"), (1, ".0115", ".016"), (1, ".016", ".021"),
        (1, ".020", ".025"),
    )),
)


def verify_inner(endpoint, probes, cases, bins, reserve, c, k, previous=None):
    ctx.prec = 384
    direction, reference = probes
    tau = Fraction(".62")
    scale = Fraction(9, 16) * ROW_START**2 / (1 - ROW_START**2)
    gram = laguerre_gram(48, endpoint, scale)
    verify(gram, [(tau, direction)], k, c, endpoint, reference)
    ctx.prec = 140
    coefficient = dict(c=str(c), tau=str(tau))
    if previous is not None:
        subdivisions = 5
        inner.load_case(ROW_START, endpoint, dict(cases[0], **coefficient), probe=probes)
        for i in range(subdivisions):
            rate_step = (endpoint - previous) / subdivisions
            a = enclose(previous + i * rate_step)
            b = enclose(previous + (i + 1) * rate_step)
            bound = inner.run_test(a, b, enclose(INNER_RADIUS), 250)
            assert bound < -enclose(Fraction(".08"))
    covered = INNER_RADIUS
    rho = enclose(endpoint)
    for index, ll, rr in bins:
        lo, hi = map(Fraction, (ll, rr))
        assert lo <= covered < hi
        covered = hi
        inner.load_case(ROW_START, endpoint, dict(cases[index], **coefficient), probe=probes)
        bound = inner.run_test(rho, rho, enclose(hi), 250, lower_radius=enclose(lo))
        if endpoint == Fraction(".860"):
            assert bound < -enclose(Fraction(".0746"))
        margin = (-bound * enclose(lo**2)).lower()
        assert margin > enclose(reserve), (endpoint, lo, hi, margin)
        print("D875 endpoint annulus", endpoint, lo, hi, "deficit", margin, flush=True)
    assert covered == OUTER_RADIUS



def hybrid_row(lo, cut):
    scale = Fraction(9, 16) * ROW_START**2 / (1 - ROW_START**2)
    old = [(Fraction(0), Fraction(".19")/scale,
            enclose(Fraction(".24"))*enclose(scale).sqrt(), True)]
    old.extend((a/scale, None if b is None else b/scale, enclose(c), False)
               for a, b, c in RATIO_ROWS)
    sharp = sharp_rows(lo, fine=True)
    return ([(a, cut if b is None else min(b, cut), w, near)
             for a, b, w, near in old if a < cut]
            + [(max(a, cut), b, w, near) for a, b, w, near in sharp if b is None or cut < b])


def relative_chord_charge(lo, hi):
    record, = [tuple(map(Fraction, r)) for r in ROWS
               if Fraction(r[0]) == lo and Fraction(r[1]) == hi]
    _, _, tau, finite, tail = record
    c = finite + tail
    lower, upper = enclose(lo), enclose(hi)
    e = arb(1).exp()
    b1 = 2*arb.pi().sqrt() + (arb(2)/e).sqrt()
    b2 = (4*arb.pi().sqrt()*(-arb(1)/2).exp() + (arb(2)/e).sqrt()
          + 4*(arb(3)/2)**(arb(3)/2)*(-arb(3)/2).exp())
    angular = (3*upper*b1 + b2/lower)/(1-upper*upper)**(arb(5)/2)
    cutoff = Fraction(20)
    ratio = max((1/value if near else enclose(min(cutoff, b or cutoff)).sqrt()/value).upper()
                for a, b, value, near in sharp_rows(lo, fine=True) if a < cutoff)
    tail_moment = arb(2)/3 * enclose(cutoff).gamma_upper(arb(3)/2)
    curvature = angular*(ratio*enclose(tau/(1-c)) + tail_moment/enclose(INNER_RADIUS**2))
    assert curvature < 11759
    return enclose(Fraction(11759) * (hi-lo)**2 / 2)


def verify_third_slab(data, edges, direction, caps, workers):
    lo, hi = Fraction(".860"), Fraction(".865")
    ctx.prec = 384
    reserve = Fraction(".000016")
    verify_endpoint(data["endpoints"][2], (hi, "875", OUTER_RADIUS, reserve), edges, workers,
                    (REFERENCE, direction, caps))
    verify_chord(lo, hi, Fraction("3.34"), Fraction(".0000104"), reserve)
    charge = relative_chord_charge(lo, hi)
    assert (enclose(Fraction(".0746")).sqrt() + enclose(Fraction(".0188")).sqrt())**2 > charge
    print("relative chord charge", charge, flush=True)

    ctx.prec = 384
    scale = Fraction(9, 16) * ROW_START**2 / (1 - ROW_START**2)
    tau = Fraction(".66")
    gram = laguerre_gram(48, hi, scale)
    verify(gram, [(tau, direction)], Fraction(".9825"), Fraction(".983"), hi, REFERENCE)
    old_price = dict(data["phase"][0], c=".983", tau=".66")
    inner.load_case(ROW_START, hi, old_price, probe=(direction, REFERENCE))
    rho, radius = enclose(hi), enclose(INNER_RADIUS)
    for start in range(860, 865):
        a,b = (enclose(Fraction(i, 1000)) for i in (start, start+1))
        assert inner.run_test(a, b, radius, 200) < -enclose(Fraction(".0077"))
    bound = inner.run_test(rho, rho, enclose(Fraction(".0115")), 200, lower_radius=radius)
    assert bound < -enclose(Fraction(".0553"))

    row = hybrid_row(lo, Fraction(".20"))
    gram, tail = sharp_gram(row, hi, 48)
    vector = probe_vector(direction, 48, hi, REFERENCE)
    precision = arb_mat([[int(i == j) for j in range(48)] for i in range(48)])
    precision -= enclose(tau) * vector * vector.transpose()
    positive_pivots(precision)
    finite = enclose(Fraction(".8637"))
    positive_pivots(finite * precision.inv() - gram)
    assert finite + tail < enclose(Fraction(".864"))
    inner.configure_width_grid(360, Fraction(1, 25))
    phase = dict(data["hybrid_phase"], c=".864", tau=".66")
    inner.load_case(lo, hi, phase, probe=(direction, REFERENCE), radial_row=row)
    covered = Fraction(".0115")
    for a0,b0,h0 in [(".0115",".0165","1"),(".016",".021","1"),
                     (".020",".0235","1"),(".023",".025",".92")]:
        a,b,h = map(Fraction,(a0,b0,h0))
        assert a <= covered < b
        covered = b
        value = inner.run_test(rho, rho, enclose(h*b), 250, lower_radius=enclose(h*a))
        k = enclose(h)
        bound = inner.TAU-k*inner.GAMMA+k*k*(value+inner.GAMMA-inner.TAU)
        assert bound < -enclose(Fraction(".0188")), (a,b,bound)
        print("D875 hybrid relative coefficient", a, b, bound.upper(), flush=True)
    assert covered == OUTER_RADIUS

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with lzma.open(RECEIPT, "rt") as source:
        data = json.load(source)
    points = json.loads(WITNESSES.read_text())["point_rank_one"]
    point, = [rec for rec in points if Fraction(rec["rate"]) == REFERENCE]
    direction = tuple(point["direction"])
    assert len(direction) == 48
    edges = tuple(map(Fraction, data["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(lo > hi for lo, hi in zip(edges, edges[1:]))
    assert len(data["endpoints"]) == len(ENDPOINTS) + 1
    verify_rows()
    verify_conditional_bridge()
    ctx.prec = 384
    caps = tuple(map(Fraction, point["caps"]))
    verify_quantile_caps(direction, REFERENCE, *map(Fraction, point["thresholds"]), *caps)
    previous = None
    previous_reserve = None
    for data_row, (r, reserve, c, k, limit, bins) in zip(data["endpoints"][:len(ENDPOINTS)], ENDPOINTS, strict=True):
        directed_caps = tuple(map(Fraction, limit))
        assert all(tight <= wide for tight, wide in zip(caps, directed_caps))
        ctx.prec = 384
        verify_endpoint(data_row, (r, "875", OUTER_RADIUS, reserve), edges, args.workers,
                        (REFERENCE, direction, directed_caps))
        rate, deficit, c, k = map(Fraction, (r, reserve, c, k))
        verify_inner(rate, (direction, REFERENCE), data["phase"], bins, deficit, c, k, previous)
        if previous is not None:
            verify_chord(previous, rate, Fraction("3.15"), previous_reserve, deficit)
        previous, previous_reserve = rate, deficit
    verify_third_slab(data, edges, direction, caps, args.workers)


if __name__ == "__main__":
    main()
