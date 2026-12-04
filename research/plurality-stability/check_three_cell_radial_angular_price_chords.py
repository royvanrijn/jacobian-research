"""Directed sharp-row endpoint prices and the aligned-arc rate chords."""

import json
import lzma
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_radial_angular_price_band import certify_price, verify_tree
from check_three_cell_radial_angular_prices import FIRST, enclose, positive_pivots
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows


RECEIPT = Path(__file__).with_name("three_cell_radial_angular_price_chords.json.xz")
ANCHOR = Q(401, 500)
PROBE_RATE = Q(4, 5)
RADIUS = Q(3, 200)
DEGREE = 32
ENDPOINTS = (
    (Q(161, 200), Q(17, 10**6), Q(17, 25)),
    (Q(81, 100), Q(108, 10**7), Q(17, 25)),
    (Q(163, 200), Q(108, 10**7), Q(69, 100)),
    (Q(41, 50), Q(108, 10**7), Q(7, 10)),
)


def verify_radial(rate, finite, row_weight, tau, fine=False):
    """Check Q_r <= c int d_sh |z|² + tau |beta|² at an endpoint."""
    gram, tail = sharp_gram(sharp_rows(rate, fine), rate, DEGREE)
    assert enclose(finite) + tail < enclose(row_weight) < 1
    direction = [enclose(Q(z, 2**24)*(PROBE_RATE/rate)**j)
                 for j, z in enumerate(FIRST, 1)]
    vector = arb_mat([[x] for x in direction + [arb(0)]*(DEGREE-len(direction))])
    precision = arb_mat([[int(i == j) for j in range(DEGREE)] for i in range(DEGREE)])
    precision -= enclose(tau)*vector*vector.transpose()
    positive_pivots(precision)
    return positive_pivots(enclose(finite)*precision.inv()-gram)


def verify_interpolation():
    cap = arb(3)
    r = enclose(ENDPOINTS[-1][0])
    d = 1-r**2
    curvature = 3/(2*arb.pi()**2) * (1/d+r*(-r).acos()/(d*d.sqrt()))
    assert curvature < cap

    start, start_margin = ANCHOR, Q(44, 10**7)
    for end, end_margin, _ in ENDPOINTS:
        chord_charge = Q(3, 2)*(end-start)**2
        # The error at interpolation weight lambda is at most
        # chord_charge * lambda * (1-lambda). Minimize the resulting
        # lower reserve on the line. The line minimum is a valid lower
        # bound on the segment even when the vertex is outside it.
        minimum = start_margin-(end_margin-start_margin-chord_charge)**2/(4*chord_charge)
        if minimum <= Q(1, 10**6):
            minimum = min(start_margin, end_margin)-chord_charge/4
        assert minimum > Q(1, 10**6)
        start, start_margin = end, end_margin


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with lzma.open(RECEIPT, "rt") as source:
        data = json.load(source)
    edges = tuple(map(Q, data["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(a > b for a, b in zip(edges, edges[1:]))
    assert len(data["endpoints"]) == len(ENDPOINTS)
    for slab, (rate, margin, tau) in zip(data["endpoints"], ENDPOINTS):
        ctx.prec = 384
        assert Q(slab["rate"]) == rate
        row_weight = Q(slab["row_weight"])
        fine = rate == Q(41, 50)
        pivot = verify_radial(rate, Q(slab["finite"]), row_weight, tau, fine)
        prices = slab["prices"]
        required = sorted({str(ind) for _, ind in slab["accepted"]})
        jobs = [(rate, rate, edges, ind, prices[ind], row_weight, Q(1), True, fine)
                for ind in required]
        if args.workers == 1:
            results = dict(map(certify_price, jobs))
        else:
            with ProcessPoolExecutor(args.workers) as pool:
                results = dict(pool.map(certify_price, jobs))
        bound = verify_tree(slab, prices, results, tau, RADIUS)
        assert bound < -margin, (rate, bound, margin)
        print(f"endpoint {rate}, {len(slab['accepted'])} excluded triangles, "
              f"{len(slab['local'])} inner triangles, margin {float(-bound):.9g}, "
              f"radial pivot {float(pivot):.9g}", flush=True)
    verify_interpolation()


if __name__ == "__main__":
    main()
