"""Global single and joint D900 price cover at 1801/2000 and the chord from .899."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import permutations, product
import json
import lzma
from pathlib import Path

from flint import arb, ctx
import numpy as np

import check_three_cell_d900_band_joint as joint
import check_three_cell_d900_full_0888 as full
from check_three_cell_d900_exterior_0890 import evaluate
from check_three_cell_d900_joint_moment_0920 import SCALE
from check_three_cell_scaled_hermite_chord import simplex_terms

DATA = Path(__file__).with_name("three_cell_d900_global_prices.json.xz")
RATE = Q(1801, 2000)
MARGIN = Q("0.00000155")


def joint_cost(packet, rate=RATE):
    """Same continuum test as band_joint.replay, before choosing a region."""
    assert Q(packet["rate"]) == rate and Q(packet["c"]) == Q(4, 5)
    edges = tuple(map(Q, packet["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    masses = tuple(a - b for a, b in zip(edges, edges[1:]))
    assert min(masses) > 0
    g = tuple(tuple(map(Q, row)) for row in packet["template"])
    assert len(g) == len(masses) and g[-1] == (0, 0, 0) and all(sum(row) == 0 for row in g)
    assert all(sum(a*b for a, b in zip(masses, col, strict=True)) == 0 for col in zip(*g, strict=True))
    theta = tuple(tuple(map(Q, row)) for row in packet["theta"])
    assert len(theta) == 2 and all(len(row) == 2 for row in theta) and theta[0][1] == theta[1][0]
    price = packet["price"]
    assert len(price["eta"]) == 2 and all(len(row) == 3 for row in price["eta"])
    schedule = ((Q(0), Q(4, 5)),)
    coeff = joint.directions()
    residual = joint.complete(rate, coeff, joint.sharp_rows(rate, True), price, theta,
                              schedule, edges, g, Q(packet["tail"]))
    _, cost = joint.certify_price((rate, rate, edges, 0, price, schedule, Q(1), True, True,
                                   (Q(1), coeff), tuple(packet["resolution"])), radial_residual=residual)
    return cost + joint.VALUE_ERROR


def verify(job):
    kind, index, (packet, cap) = job
    value = joint_cost(packet) if kind == "joint" else evaluate((RATE, packet))
    assert value <= Q(cap), (kind, index, value, cap)
    print("verified", kind, index, cap, flush=True)


def replay(data, workers):
    jobs = [(kind, i, row) for kind in ("joint", "single") for i, row in enumerate(data[kind])]
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(verify, jobs))
    print("all intercepts verified", len(jobs), flush=True)


def load():
    return json.loads(lzma.decompress(DATA.read_bytes()))


def price_rows(data):
    ctx.prec = 220
    records, caps = zip(*data["single"])
    raw = full.make_price_bank(RATE, records, list(map(Q, caps)), data["recipes"])
    single = [(c, i-j, j-k, tau) for c, tau, (i, j, k) in raw]
    assert all(tau > 0 for *_, tau in single)
    both, theta = joint_rows(data["joint"])
    return single, both, theta


def joint_rows(packets):
    theta = packets[0][0]["theta"]
    assert all(packet["theta"] == theta for packet, _ in packets)
    (a, b), (d, c) = (tuple(map(Q, row)) for row in theta)
    assert a > 0 and b == d and a*c > b*b
    both = []
    for packet, cap in packets:
        for perm in permutations(range(3)):
            # One simultaneous relabeling, even when the first head has ties.
            row = [Q(cap)]
            for eta in packet["price"]["eta"]:
                i, j, k = (Q(eta[h], SCALE) for h in perm)
                row.extend([i-j, j-k])
            both.append(tuple(row))
    return both, (a, b, c)


def cover(single, both, theta, *, margin=MARGIN, inner=None):
    """Dyadic square pairs. Use floating point only to pick a price to try."""
    from math import lcm
    size = 2**25
    a, b, c = theta
    matrix = np.kron(np.array([[a, b], [b, c]], dtype=float), [[2, -1], [-1, 2]])
    one = np.array(single, dtype=float)
    two = np.array(both, dtype=float)
    counts = Counter()

    # Use a common multiplier including the quadratic coefficients.
    def scaled(row, quad):
        k, *linear = row
        values = [(k + margin)*size**2] + [v*size for v in linear] + list(quad)
        den = lcm(*(v.denominator for v in values))
        return tuple(int(den*v) for v in values)

    first = [scaled(row[:3], row[3:]) for row in single]
    second = [scaled(row, theta) for row in both]

    def visit(x, y, s, u, v, t):
        if (1000*(x-s) >= 138*size or 1000*(y-s) >= 125*size or
                (1000*(x-s) >= 124*size and 10000*(y-s) >= 862*size)):
            counts["strip"] += 1
            return
        if x-s > 2*(y+s) or y-s > 2*(x+s):
            counts["order"] += 1
            return
        e = 2*(x*x+y*y-x*y)
        h, k = 4*x-2*y, 4*y-2*x
        upper = e+s*(abs(h)+abs(k)+6*s)
        if (inner(x, y, s, upper, size) if inner else 10000**2*upper <= (259*size)**2):
            counts["inner"] += 1
            return

        if first:
            score = one @ [1, x/size, y/size, e/size**2] + (s/size)*(
                abs(one[:, 1]+(h/size)*one[:, 3]) + abs(one[:, 2]+(k/size)*one[:, 3])
                + (6*s/size)*one[:, 3])
            w, i, j, tau = first[score.argmin()]
            if w+i*x+j*y+tau*e + s*(abs(i+tau*h)+abs(j+tau*k)+6*tau*s) <= 0:
                counts["single"] += 1
                return

        # Delay the second factor while a split of the first is cheaper.
        attempt = (1000*s <= 3*size and
                   (1000**2*e >= (80*size)**2 or
                    (4000*s <= size and 1000*x < 19*size and 1000*y > (16 if inner else 23)*size)))
        if attempt:
            z = np.array([x, y, u, v])/size
            r = matrix @ z
            score = two @ [1, *z] + r @ z + abs(two[:, 1:]+2*r) @ [s/size, s/size, t/size, t/size]
            w, i, j, l, m, A, B, C = second[score.argmin()]
            f = 2*(u*u+v*v-u*v)
            p, q = 4*u-2*v, 4*v-2*u
            val = w+i*x+j*y+l*u+m*v+A*e+B*(h*u+k*v)+C*f
            linear = (s*(abs(i+A*h+B*p)+abs(j+A*k+B*q))
                      + t*(abs(l+B*h+C*p)+abs(m+B*k+C*q)))
            if val + linear + 6*(A*s*s+2*abs(B)*s*t+C*t*t) <= 0:
                counts["joint"] += 1
                return
            if 10*t > 17*s:
                assert t >= 2 and t % 2 == 0
                for du, dv in product((-t//2, t//2), repeat=2):
                    visit(x, y, s, u+du, v+dv, t//2)
                return
        assert s >= 2 and s % 2 == 0, (x, y, s, u, v, t)
        for dx, dy in product((-s//2, s//2), repeat=2):
            visit(x+dx, y+dy, s//2, u, v, t)

    visit(size//8, size//8, size//8, 0, 0, size//2)
    print("leaves", dict(counts), "total", sum(counts.values()), "reserve", margin)


def chord():
    assert sum(v*v for v in joint.directions()[1])*Q(2, 9) < Q(1, 4)
    left, reserve = Q(".899"), Q(".00000154")
    curvature = Q(53, 10)
    ctx.prec = 200
    band = arb(".89975 +/- .00075")
    assert band.contains(arb(899)/1000) and band.contains(arb(1801)/2000)
    assert 10*simplex_terms(band)[2] < 53
    loss = curvature*(RATE-left)**2/8
    assert min(reserve, MARGIN) > loss
    print("chord loss at most", loss, "exterior surplus at least", min(reserve, MARGIN)-loss)


if __name__ == "__main__":
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cover-only", action="store_true", help="assume stored intercept caps")
    args = parser.parse_args()
    data = load()
    if args.cover_only:
        print("conditional on stored intercept caps")
    else:
        replay(data, args.workers)
    cover(*price_rows(data))
    chord()
