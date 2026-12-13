"""Signed D900 bounds and simultaneous prices on [.9025,.920]."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
import json
import lzma
from pathlib import Path

from flint import arb_mat, ctx
import numpy as np

import check_three_cell_d900_contact_9025 as ct
import check_three_cell_d900_two_probe_relative_chord_0920 as tp
import check_three_cell_sharp_aligned_pair as ap
from check_three_cell_d900_weighted import verify_corner
from check_three_cell_radial_angular_prices import enclose, positive_pivots

DATA = Path(__file__).with_name("three_cell_d900_signed_band_0920.json.xz")
A, C = ct.C, Q(".92")
DEBIT = Q("7.34")*(C-A)**2/2
MARGIN = Q(".000010")
# Lower y, upper y and upper x in thousandths. Ordering gives y <= 2x.
REGIONS = ((115, 125, 124), (105, 115, 115))


def signed(k):
    ctx.prec = 2000
    left, right = tp.EDGES[k:k+2]
    n = 68
    gram, cap = ap.gram(left, right, n, 1, "reciprocal")
    energy = ap.energy(left, right, n, 64)
    assert ap.tail(right, n, 64, cap) < enclose(Q(".0002"))
    for (a, b, w, o), (l, h, d, p) in zip(
            ap.lower_rows(left, 1), tp.sharp_rows(left, True), strict=True):
        assert (a, b, o) == (l, h, p) and w > enclose(Q("1.015"))*d
    probes = tp.probes(right)
    basis = arb_mat([[p[i, 0] if i < tp.DEGREE else 0 for p in probes]
                     for i in range(2*n)])
    response = gram*basis
    finite = gram*energy*gram
    for c, a, b in [(".9998", ".64", "-.06"), (".95", ".68", "0")]:
        penalty = arb_mat([[enclose(Q(a)), 0], [0, enclose(Q(b))]])
        positive_pivots(enclose(Q(c))*gram - finite +
                        response*penalty*response.transpose())

    # Check the radial-only comparison independently of the signed estimates.
    tau, coeff = [(".722", ".9364"), (".8", ".948"), (".91", ".9591"),
                  ("1.077", ".9699"), ("1.154", ".9852")][k-3]
    tp.two_probe_cap(left, right, Q(tau), Q(0), Q(coeff))

    j, q = Q("13.46"), Q("17.1")
    t1, t2, c, kappa = tp.WITNESSES[k]
    assert Q(".68") < j*Q(".0498")*Q("1.015")
    assert c*j+t1+t2*Q(32, 3) < q
    tp.configure(left, right)
    lo, hi, u = tp.UC.lo, tp.UC.hi, tp.UC.u
    for m in range(2, len(tp.SPECTRAL_CAPS[k])+1, 2):
        assert m*u*(3-(m-1)*u**2)/(1+u**2)**2 < enclose(Q("4.4"))
    assert enclose(Q("4.4"))*(hi-lo)**2/2 < enclose(Q(".13")*kappa)
    assert j+Q(".13")*(q-j) < 14
    assert enclose(Q(".020"))*(lo.sqrt()+hi.sqrt())**2 > enclose(14*kappa)
    print("verified signed and radial bounds", left, right, flush=True)


def bank(packets):
    rows, theta = ct.prices.joint_rows(packets)
    return rows, theta, np.array(rows, dtype=float), tuple(map(float, theta))


def quadratic(x, y, u, v, theta):
    a, b, c = theta
    return 2*(a*(x*x+y*y-x*y) + b*((2*x-y)*u+(2*y-x)*v) + c*(u*u+v*v-u*v))


def choose(corners, prices):
    rows, theta, matrix, params = prices
    # Floating point only selects an affine part. Return exact upper values.
    z = np.array(corners, dtype=float)
    values = z @ matrix[:, 1:].T + matrix[:, 0] + quadratic(*z.T, params)[:, None]
    k = values.max(axis=0).argmin()
    c, x, y, u, v = rows[k]
    return [c + x*i + y*j + u*s + v*t + quadratic(i, j, s, t, theta) + MARGIN
            for i, j, s, t in corners]


def cover(left, right):
    ctx.prec = 220
    assert ct.simplex_terms(enclose(C))[2] < enclose(Q("7.34"))
    first, second = ct.prices.joint.directions()
    assert Q(2, 9)*sum(v*v for v in second) < Q(".405")**2
    assert Q(2, 9)*sum((v-Q(".439")*u)**2 for u, v in
                       zip(first, second, strict=True)) < Q(".374")**2
    banks = bank(left), bank(right)

    def visit(box, depth=0):
        (x, xmax), (y, _), (u, U), (v, V) = box
        if y > 2*xmax or u-V > Q(".405") or v-U > Q(".405") or U < Q(".439")*x-Q(".374"):
            return 0
        corners = list(product(*box))
        a, b = [choose(corners, prices) for prices in banks]
        if all(verify_corner(i, j, DEBIT) for i, j in zip(a, b, strict=True)):
            return 1
        assert depth < 48, box
        axis = max(range(4), key=lambda h: (box[h][1]-box[h][0])*(2 if h < 2 else 1))
        lo, hi = box[axis]
        mid = (lo+hi)/2
        return sum(visit(box[:axis]+[interval]+box[axis+1:], depth+1)
                   for interval in ((lo, mid), (mid, hi)))

    for y, top, x in REGIONS:
        box = [(Q(y, 2000), Q(x, 1000)), (Q(y, 1000), Q(top, 1000)),
               *((Q("-.405"), Q(".405")),)*2]
        print("verified region", y, x, "accepted boxes", visit(box), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--skip-prices", action="store_true")
    args = parser.parse_args()
    assert __debug__ and tp.EDGES[3] == A and tp.EDGES[8] == C
    _, left, _ = ct.assemble(json.loads(lzma.decompress(ct.DATA.read_bytes())))
    right = json.loads(lzma.decompress(DATA.read_bytes()))
    cover(left, right)
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(signed, range(3, 8)))
    if not args.skip_prices:
        jobs = [(rate, "joint", r, cap) for rate, group in [(C, right), (A, left)]
                for r, cap in group]
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(ct.verify, jobs))


if __name__ == "__main__":
    main()
