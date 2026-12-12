"""Directed exterior reserve at .899 and rational rotation cuts for the two contact slopes."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q

import numpy as np
from flint import arb, ctx

import check_three_cell_d900_band_slabs as band
from check_three_cell_scaled_hermite_chord import enclose, simplex_terms

A, B, C = map(Q, (".899", ".899025", ".9001"))
RESERVE = Q(".00000154")


def cuts():
    ctx.prec = 200
    v, s, h, k, f = map(Q, (".9451", ".454", "6.11995", ".494452", "5.68733"))
    w = 2*v*v - 1
    assert 0 < w < v
    for n in range(1, 50):
        assert (n/B + h)*B**n < k*s**n + f*(2*v**n - w**n)
    assert (50/B + h)*(B/v)**50 < f and 51*B < 50*v
    ta, pa, _ = simplex_terms(enclose(A))
    cap = enclose(k)*simplex_terms(enclose(s))[0] + enclose(2*f/3) - enclose(h)*ta
    assert cap < enclose(Q("1.08711")) and pa > enclose(Q("1.02688"))
    assert Q(".06023")*(B-A) < RESERVE
    print("upper slope at B for centered value >= T(A):", cap.upper())

    v, s, h, d, k, f = map(Q, (".9119", ".001", "87.081", "16.47089", "1686.002", "80.26915"))
    w = 2*v*v - 1
    assert 0 < w < v
    def remainder(n):
        return 2*((A/C)**n - 1 + n*(C-A)/C)/(C-A)**2
    for n in range(1, 50):
        assert remainder(n) > h + d*n/C - k*(s/C)**n - f*(2*(v/C)**n - (w/C)**n)
    assert remainder(50) > h + d*50/C and remainder(51)-remainder(50) > d/C
    base = enclose(k)*simplex_terms(enclose(s))[0] + enclose(2*f/3)
    eps = Q(".00001")
    surplus = arb(1)
    for i in range(128):
        lo, hi = (A + (C-A)*j/128 for j in (i, i+1))
        r = enclose((lo+hi)/2) + arb(0, enclose((hi-lo)/2))
        t, p, _ = simplex_terms(r)
        # Uniform upper on T'' from A to hi.
        u = enclose((A+hi)/2) + arb(0, enclose((hi-A)/2))
        q = simplex_terms(u)[2]
        lower = enclose(h)*t + enclose(d/C)*r*(p-enclose(eps)) - base
        loss = enclose((hi-A)**2/2)*max(arb(0), (q-lower).upper()) + enclose((hi-A)*eps)
        surplus = min(surplus, (enclose(RESERVE)-loss).lower())
    print("reverse tangent surplus for slope excess <= 1e-5:", surplus)
    assert surplus > 0


def exterior(workers):
    data = band.load_xz(band.files(A)[1])
    assert Q(data["rate"]) == A and Q(data["inner_radius"]) == band.RADIUS == Q(".0259")
    with ProcessPoolExecutor(workers) as pool:
        values = list(pool.map(band.cost, [(A, rec) for rec in data["records"]]))
    ctx.prec = 220
    full = band.old_full
    bank = full.make_price_bank(A, data["records"], values, data["recipes"])
    full.R2 = band.RADIUS**2
    band.verify_quantile_caps(band.anc.DIRECTION, band.anc.REF,
                              *map(Q, [*full.E["thresholds"], *full.E["caps"]]))
    # The six cited boxes from the .899 band each give more than 1e-5.
    boxes = [tuple(map(Q, row.split())) for row in (
        ".121 .1395 .0605 .0905", ".095 .1165 .079 .1172", ".014 .020 .0197 .0258",
        ".0697 .0825 .0771 .0894", ".0833 .0914 .0948 .1022", ".1336 .1388 .1192 .1255")]
    assert RESERVE < Q(".00001")
    assert band.WEST == Q(".138") and band.NORTH == Q(".125")
    matrix = np.array([[float(c), float(t), float(a-b), float(b-d)] for c,t,(a,b,d) in bank])
    counts = Counter()

    def visit(triangle, depth):
        if all(x >= band.WEST for x,y in triangle) or all(y >= band.NORTH for x,y in triangle):
            counts["cited"] += 1
            return
        if max(map(band.energy, triangle)) <= full.R2:
            counts["inner"] += 1
            return
        for j, (l,r,u,v) in enumerate(boxes):
            if all(l <= x <= r and u <= y <= v and x <= 2*y for x,y in triangle):
                counts[f"box {j+1}"] += 1
                return
        pts = band.geometry(triangle)
        assert pts
        # Floating point chooses a witness only. The acceptance test uses rational arithmetic.
        trial = matrix @ np.array([[1., float(e), float(x), float(y)] for (x,y),e in pts]).T
        price = bank[int(trial.max(axis=1).argmin())]
        if band.upper(price, pts) <= -RESERVE:
            counts["price"] += 1
            return
        assert depth < 19, triangle
        for child in band.subdivide(triangle):
            visit(child, depth+1)

    u, v = band.anc.CAPS
    zero = Q(0), Q(0)
    visit((zero, (u,u/2), (u,v)), 0)
    visit((zero, (u,v), (v/2,v)), 0)
    print("exterior reserve", RESERVE, "raw", len(values), "prices", len(bank), sorted(counts.items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--cuts-only", action="store_true")
    args = parser.parse_args()
    cuts()
    if not args.cuts_only:
        exterior(args.workers)
