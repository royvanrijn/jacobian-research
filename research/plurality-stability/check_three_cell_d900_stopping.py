"""Stopping chords at .90252 and a four-slab comparison through .90264.

Assume the earlier continuum price caps, slab charges and signed bounds.
The default also checks the new terminal Gram and both restricted annuli.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import hashlib
from itertools import product
import json
import lzma
from math import lcm
from pathlib import Path

import numpy as np
from flint import arb_mat, ctx

import check_three_cell_d900_band_slabs as band
import check_three_cell_d900_two_probe_relative_chord_0920 as tp
import check_three_cell_sharp_aligned_pair as ap
import check_three_cell_d900_global_prices as prices
from check_three_cell_scaled_hermite_chord import enclose, simplex_terms

D = Path(__file__).parent
HASHES = {
    "weighted": "5bfb150107d67979117c5e21a9989e653883455a725201c7e451df6be3e9366d",
    "global_prices": "2ed3d58d958be57cce18e6ba103ffdf975c925133003a18cb64af2d71fcfc801",
    "contact_9025": "447303e4a8902daaf4ffe36a5fca4e844d1d9bae634f539f02888800bf8e0042",
}


def read(name):
    raw = (D / f"three_cell_d900_{name}.json.xz").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == HASHES[name]
    return json.loads(lzma.decompress(raw))


def bank():
    single = []
    for packet, cap in read("weighted")["right"]:
        i, j, k = sorted(Q(v, prices.SCALE) for v in packet["price"]["eta"])
        tau = Q(packet["tau"])
        assert tau > 0
        single.append((Q(cap), i-j, j-k, tau))
    data = read("contact_9025")
    joint = [r for r, _ in read("global_prices")["joint"]] + data["new"]
    right = [(joint[int(i)], cap) for i, cap in data["right_caps"].items()]
    assert len(single) == 19 and len(right) == 29 and prices.SCALE == 2**24
    return single, *prices.joint_rows(right)


def corners(x, y, s):
    for i, j in product((x-s, x+s), (y-s, y+s)):
        yield i, j, 2*(i*i+j*j-i*j)


def cover(single, joint, theta, cutoff, relative, absolute):
    # Prove both the baseline relative bound and the stronger, alternative reserve.
    size = 2**28
    counts = Counter()
    one = np.array(single, dtype=float)
    two = np.array(joint, dtype=float)
    a, b, c = map(float, theta)
    base = Q(".0015")
    assert relative >= base and absolute >= 0

    def scaled(row):
        w, *rest = row
        values = [w*size**2] + [v*size for v in rest[:-3]] + rest[-3:]
        values += [base, relative, absolute*size**2]
        den = lcm(*(v.denominator for v in values))
        return tuple(int(den*v) for v in values)

    first = [scaled([w, i, j, tau, Q(0), Q(0)]) for w, i, j, tau in single]
    second = [scaled([*row, *theta]) for row in joint]

    def accepts(row, vertices):
        *_, base, rel, cap = row
        # The same inequality must hold at all vertices of this box.
        small = large = True
        for val, e in vertices:
            if val + base*e > 0:
                return False
            small &= val + rel*e <= 0
            large &= val + cap <= 0
            if not (small or large):
                return False
        return True

    def visit(x, y, s, u, v, t):
        if (x-s > 2*(y+s) or y-s > 2*(x+s) or
                1000*(x-s) >= 138*size or 1000*(y-s) >= 115*size or
                (1000*(x+s) <= 115*size and 1000*(y-s) >= 105*size) or
                (1000*(x-s) >= 124*size and 10000*(y-s) >= 862*size) or
                1000*max(abs(u)-t, abs(v)-t, abs(u-v)-2*t) > 405*size):
            counts["outside"] += 1
            return
        xy = list(corners(x, y, s))
        upper = max(e for _, _, e in xy)
        if upper*cutoff.denominator**2 <= (size*cutoff.numerator)**2:
            counts["inside"] += 1
            return
        mat = np.array([(1, X/size, Y/size, e/size**2) for X, Y, e in xy])
        row = first[(one @ mat.T).max(axis=1).argmin()]
        w, i, j, tau, *_ = row
        if accepts(row, ((w+i*X+j*Y+tau*e, e) for X, Y, e in xy)):
            counts["single"] += 1
            return
        if 512*s <= size and 100**2*upper >= (9*size)**2:
            box = [(X, Y, U, V, e, (4*X-2*Y)*U+(4*Y-2*X)*V, f)
                   for X, Y, e in xy for U, V, f in corners(u, v, t)]
            mat = np.array([(1, X/size, Y/size, U/size, V/size,
                             (a*e+b*g+c*f)/size**2) for X, Y, U, V, e, g, f in box])
            row = second[(two @ mat[:, :5].T + mat[:, 5]).max(axis=1).argmin()]
            w, i, j, l, m, A, B, C, *_ = row
            if accepts(row, ((w+i*X+j*Y+l*U+m*V+A*e+B*g+C*f, e)
                             for X, Y, U, V, e, g, f in box)):
                counts["joint"] += 1
                return
            if t > 2*s:
                assert t % 2 == 0
                for U, V, _ in corners(u, v, t//2):
                    visit(x, y, s, U, V, t//2)
                return
        assert s % 2 == 0, (x/size, y/size, u/size, v/size, upper**.5/size)
        for X, Y, _ in corners(x, y, s//2):
            visit(X, Y, s//2, u, v, t)

    visit(size//8, size//8, size//8, 0, 0, size//2)
    print("leaves", dict(counts), "total", sum(counts.values()))


RATES = tp.EDGES[3:8]
START, END = Q(".9025"), Q(".90264")
REL, ABS = Q(".0063"), Q(".00000872")


def annulus(bounds):
    packet = read("contact_9025")["annuli"][-1]
    assert packet["bounds"] == [".012", ".01675"]
    assert (packet["width"], packet["density"]) == (780, 2000)
    assert Q(".012") <= Q(bounds[0]) < Q(bounds[1]) <= Q(".01675")
    record = dict(packet, bounds=bounds, reserve=str(REL))
    assert not packet.get("sector")
    band.evaluate_inner((record, START))
    print("verified annulus", bounds, "reserve", REL, flush=True)


def terminal():
    # AP7 on the degenerate interval consisting of the final knot.
    ctx.prec = 2000
    r, n = RATES[-1], 68
    gram, cap = ap.gram(r, r, n, 1, "reciprocal")
    assert ap.tail(r, n, 64, cap) < enclose(Q(".0002"))
    energy = ap.energy(r, r, n, 64)
    p = tp.probes(r)[0]
    column = arb_mat([[p[i, 0] if i < tp.DEGREE else 0] for i in range(2*n)])
    y = gram*column
    tp.positive_pivots(enclose(Q(".93"))*gram - gram*energy*gram
                       + enclose(Q(".68"))*y*y.transpose())
    # Compare each TP2 row directly with the terminal AP7 weight.
    rows = list(ap.lower_rows(r, 1))
    for rate in RATES[:-1]:
        for l, h, d, root in tp.sharp_rows(rate, True):
            for a, b, w, sqrt in rows:
                if (b is not None and b <= l) or (h is not None and h <= a):
                    continue
                if root == sqrt:
                    assert d < w
                elif root:
                    assert h is not None and d*enclose(h).sqrt() < w
                else:
                    assert w*enclose(a).sqrt() > d
    print("verified terminal Gram and all four row comparisons", flush=True)


def noise(r):
    return (1-enclose(r)**2).sqrt()/enclose(r)


def chords():
    ctx.prec = 220
    assert RATES == tuple(map(Q, (".9025", ".906", ".9095", ".913", ".9165")))
    s = list(map(noise, RATES))
    witnesses = tp.WITNESSES[3:7]

    def weight(i, j):
        return enclose(witnesses[i][3])*(1+2*(s[i+1]-s[j])/(s[i]-s[i+1]))

    # The coefficient of the horizontal variable is nonnegative. At its
    # right endpoint the maximum over the second-moment ratio is at a knot.
    zlist = [Q(0), Q(32, 3)]
    for a, b, c, _ in witnesses[:3]:
        zlist.append((14*(1-c)-a)/b)
    t = s[0]-noise(Q(".90252"))
    m = enclose(Q(".0015"))*s[0]
    for j, cap in enumerate(("-.000574", "-.000432", "-.0000239"), 1):
        highs = []
        for z in zlist:
            assert 0 <= z <= Q(32, 3)
            u = s[j]*enclose(Q(".64")-Q(".06")*z) if j == 3 else 0
            cost = sum(weight(i, j)*enclose(min(Q(14), (a+b*z)/(1-c)))
                       for i, (a, b, c, _) in enumerate(witnesses[:j]))
            val = -m+t/(s[0]-s[j])*(m+u+cost)
            assert val < enclose(Q(cap))
            highs.append(val.upper())
        print("stop", j, "upper", max(highs))

    # Unconditional four-slab inequality, using the radial-only TP1 bounds
    # checked by SB92. Each radial share is at most .13 of its slab charge.
    debit = sum(weight(i, 4) for i in range(4))
    assert debit < enclose(Q(".03017"))
    assert debit - enclose(Q(".0698"))*s[4] < -enclose(Q(".00029"))
    assert debit*enclose(Q(".13")*Q("1.077")) + enclose(Q(".68"))*s[4] < enclose(Q(".302"))
    t = (s[0]-noise(END))/(s[0]-s[4])
    surplus = (1-t)*enclose(REL)*s[0]-t*enclose(Q(".302"))
    assert surplus > enclose(Q(".000017"))
    print("four-slab debit", debit.upper(), "scaled surplus", surplus.lower())


def rotation():
    ctx.prec = 220
    v, s, h, k, f = map(Q, (".9476", ".42", "6.17998", ".43200", "5.81900"))
    w = 2*v*v-1
    assert 0 < w < v and 0 < s < START < END < v < 1
    for n in range(1, 50):
        assert (n/END+h)*END**n < k*s**n + f*(2*v**n-w**n)
    assert (50/END+h)*(END/v)**50 < f and 51*END < 50*v
    ta, pa, _ = simplex_terms(enclose(START))
    slope = enclose(k)*simplex_terms(enclose(s))[0]+enclose(2*f/3)-enclose(h)*ta-pa
    assert slope < enclose(Q(".062"))
    assert (1-h*(END-START))*ABS-Q(".062")*(END-START) > Q(".000000032")
    print("rotation excess", slope.upper())


if __name__ == "__main__":
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stopping-only", action="store_true",
                        help="verify the .90252 corollary without new continuum tests")
    args = parser.parse_args()
    cover(*bank(), Q(".016"), REL, ABS)
    chords()
    if not args.stopping_only:
        rotation()
        with ProcessPoolExecutor(3) as pool:
            jobs = [pool.submit(terminal), pool.submit(annulus, [".012", ".0145"]),
                    pool.submit(annulus, [".0145", ".016"])]
            for job in jobs:
                job.result()
