"""Simultaneous upper prices on the complete .9005 to .9025 slab."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
import json
import lzma
import math
from pathlib import Path

import numpy as np

import check_three_cell_d900_contact_9025 as ct

DATA = Path(__file__).with_name("three_cell_d900_weighted.json.xz")
A, C = ct.A, ct.C
DEBIT = Q("5.5")*(C-A)**2/2
LOWER, UPPER = Q(".01675"), Q(".097")
MARGIN = Q(".000007")


def price(packet, cap):
    i, j, k = sorted(Q(v, ct.prices.SCALE) for v in packet["price"]["eta"])
    tau = Q(packet["tau"])
    assert tau > 0
    return Q(cap), i-j, j-k, tau


def maximum(a, b):
    # Floating selection only. Endpoints are a and b.
    d = float(DEBIT)
    t = np.clip((b-a+d)/(2*d), 0, 1)
    return (1-t)*a+t*b+d*t*(1-t)


def verify_corner(a, b, d):
    # a and b include the required margin. Test the concave quadratic
    # at both endpoints and at the vertex if it lies in (0,1).
    slope = b-a+d
    return (a <= 0 and b <= 0 and
            (slope <= 0 or slope >= 2*d or 4*d*a+slope*slope <= 0))


def cover(left, right, margin=MARGIN):
    size = 2**25
    scale = 10**15
    signs = list(product((-1, 1), repeat=2))
    assert 0 < LOWER < UPPER < Q(1, 8)
    assert margin > 0 and DEBIT > 0

    def prepare(rows):
        assert all(tau > 0 for *_, tau in rows)
        return (np.array(rows, float),
                [tuple(math.ceil(scale*z) for z in row) for row in rows])

    a, left_int = prepare(left)
    b, right_int = prepare(right)
    debit = math.ceil(DEBIT*scale*size**2)
    reserve = math.ceil(margin*scale*size**2)
    counts = Counter()
    used = Counter()

    def value(row, basis):
        return reserve+sum(z*w for z, w in zip(row, basis, strict=True))

    def visit(x, y, s):
        if x-s > 2*(y+s) or y-s > 2*(x+s):
            counts["outside"] += 1
            return
        e = 2*(x*x+y*y-x*y)
        rad = s*(abs(4*x-2*y)+abs(4*y-2*x)+6*s)
        if ((e+rad)*LOWER.denominator**2 < (size*LOWER.numerator)**2 or
                (e-rad)*UPPER.denominator**2 > (size*UPPER.numerator)**2):
            counts["outside"] += 1
            return
        points = [(x+i*s, y+j*s) for i, j in signs]
        basis = [(size**2, p*size, q*size, 2*(p*p+q*q-p*q)) for p, q in points]
        mat = np.array(basis, float).T/size**2
        f, g = a@mat, b@mat
        # A partner cannot help at a pure endpoint.
        ii = np.nonzero(f.max(axis=1) <= -float(margin)+1e-12)[0]
        jj = np.nonzero(g.max(axis=1) <= -float(margin)+1e-12)[0]
        if len(ii) and len(jj):
            costs = maximum(f[ii, None, :], g[None, jj, :]).max(axis=2)
            u, v = np.unravel_index(costs.argmin(), costs.shape)
            i, j = int(ii[u]), int(jj[v])
            if all(verify_corner(value(left_int[i], row), value(right_int[j], row), debit)
                   for row in basis):
                counts["pair"] += 1
                used[i, j] += 1
                return
        assert s > 1, (x/size, y/size, e**.5/size)
        for i, j in signs:
            visit(x+i*(s//2), y+j*(s//2), s//2)

    visit(size//16, size//16, size//16)
    print("reserve", margin, counts, flush=True)
    return used


def comparison_example(left, right):
    """Price a whole square, including the portion below the cutoff."""
    corners = list(product((Q(20, 2048), Q(22, 2048)), (Q(26, 2048), Q(28, 2048))))

    def values(row):
        c, i, j, tau = row
        return [c+i*x+j*y+2*tau*(x*x+y*y-x*y) for x, y in corners]

    def peak(a, b):
        t = min(1, max(0, (b-a+DEBIT)/(2*DEBIT)))
        return (1-t)*a+t*b+DEBIT*t*(1-t)

    f, g = list(map(values, left)), list(map(values, right))
    separate = peak(min(map(max, f)), min(map(max, g)))
    together = max(peak(a, b) for a, b in zip(f[11], g[10], strict=True))
    assert separate > -Q(".000006694") and together < -Q(".000007471")
    print("square example verified")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cover-only", action="store_true",
                        help="assume all intercept ceilings and only check the cover")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions are required")
    assert (A, C, DEBIT) == (Q(".9005"), Q(".9025"), Q(".000011"))
    data = json.loads(lzma.decompress(DATA.read_bytes()))
    old = ct.prices.load()["single"]
    left = [old[i] for i in data["reuse"]] + data["left"]
    right = data["right"]
    assert (len(left), len(right)) == (17, 19)
    if not args.cover_only:
        jobs = [(rate, "single", packet, cap)
                for rate, rows in [(A, left), (C, right)] for packet, cap in rows]
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(ct.verify, jobs))
    f, g = [price(*row) for row in left], [price(*row) for row in right]
    comparison_example(f, g)
    used = cover(f, g)
    print("distinct pairs", len(used))


if __name__ == "__main__":
    main()
